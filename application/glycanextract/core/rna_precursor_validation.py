"""RNA evidence gates: mandatory measured M/M+1, optional higher isotopes.

No compound names, retention times, scores, or quantitative values are used.
"""
import numpy as np
from scipy.ndimage import gaussian_filter1d
from .rna_signal_quality import trace_quality
from .rna_isotope_identity import spectral_peak
from .pipeline import C13


def precursor_validation(t,ms1,traces,target,z,ppm,profile,method,apex,start,end,native_correlation):
    t=np.asarray(t);ys=np.maximum(np.asarray(traces,float),0.)
    sm=gaussian_filter1d(ys[0],1.)
    p=int(np.argmin(abs(t-apex)));a=b=p
    while a>0 and t[a-1]>=start and sm[a-1]>=sm[p]*.5:a-=1
    while b<len(t)-1 and t[b+1]<=end and sm[b+1]>=sm[p]*.5:b+=1
    inside=(t>=start)&(t<=end)
    core=(t>=t[max(0,a-1)])&(t<=t[min(len(t)-1,b+1)])&inside
    tol=float(method.get('spacing_tolerance_mz',.0015))+target*float(method.get('spacing_tolerance_ppm',15))*1e-6
    mono=0;pairs=0
    for i in np.flatnonzero(inside):
        _,mz,y=ms1[i]
        m=spectral_peak(mz,y,target,ppm,profile,min_prominence_fraction=0.)
        if not m['present']:continue
        mono+=1
        if not core[i]:continue
        m1=spectral_peak(mz,y,target+C13/z,ppm,profile,min_prominence_fraction=0.)
        if m1['present'] and abs(m1['mz']-m['mz']-C13/z)<=tol:pairs+=1
    # Existing empirical background estimator, applied symmetrically: either
    # isotope may dominate; their aggregate may carry a continuous weak lobe.
    quality=[trace_quality(t,v,apex,start,end) for v in (ys[0],ys[1],ys[0]+ys[1])]
    sustained=max(q['run'] for q in quality)>=3
    bg=(t>=start-.5)&(t<=end+.5)&~inside
    ceiling=float(np.percentile(sm[bg],95)) if bg.any() else 0.
    bgpass=bool(inside.any() and sm[inside].max()>ceiling)
    correlation_ok=bool(np.isfinite(native_correlation) and native_correlation>=float(method.get('rna_min_m1_trace_correlation',.3)))
    base_pass=bool(pairs>=1 and mono>=3 and sustained)
    # Narrow evidence alternative for a background-limited M channel. This is
    # not enough by itself: finalize_validation also requires native MS1/MS2
    # coelution >=0.6, valid mass, isolation, diagnostic and ownership guards.
    weak=bool(not bgpass and quality[0]['run']<3 and quality[1]['run']>=3 and quality[1]['snr']>=3.)
    return dict(rna_validation_core_pairs=pairs,rna_validation_mono_scans=mono,
        rna_validation_m0_run=quality[0]['run'],rna_validation_m1_run=quality[1]['run'],
        rna_validation_envelope_run=quality[2]['run'],rna_validation_m1_snr=quality[1]['snr'],
        rna_validation_background_pass=bgpass,rna_validation_correlation_pass=correlation_ok,
        rna_validation_base_pass=base_pass,rna_validation_normal_pass=bgpass and correlation_ok,
        rna_validation_weak_proposed=weak)


def finalize_validation(record):
    out=dict(record)
    weak=bool(out.get('rna_validation_weak_proposed',False) and
              out.get('rna_ms2_shape_pass',False) and
              float(out.get('rna_peak_shape_correlation',0.))>=.6)
    passed=bool(out.get('rna_validation_base_pass',False) and
                (out.get('rna_validation_normal_pass',False) or weak))
    out['rna_validation_weak_accepted']=bool(passed and weak)
    out['rna_ms1_quality_pass']=passed
    out['rna_ms1_spectral_pass']=bool(out.get('rna_validation_mono_scans',0)>=3 and out.get('rna_validation_core_pairs',0)>=1)
    out['rna_required_isotope_count']=2
    out['rna_isotope_support_scans']=out.get('rna_validation_core_pairs',0)
    out['rna_ms1_quality_reason']=('measured core M/M+1; repeated precursor and sustained envelope; '+('M background-limited, repeated M+1 and unshifted MS2 corroborate' if weak else 'native isotope correlation and MS1 local background pass')) if passed else 'RNA M/M+1, repeated-precursor, sustained-envelope or background/coelution validation failed'
    # The final identity resolver consumes these guards before quantitation.
    return out
