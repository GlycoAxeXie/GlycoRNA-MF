"""Measured RNA chromatographic ownership; no RT shifts or quantification."""
import numpy as np
from scipy.ndimage import gaussian_filter1d


def _whole_window_ownership(t,y,ft,fy,apex,start,end,min_correlation=.6):
    t=np.asarray(t,float);y=np.maximum(np.asarray(y,float),0.)
    ft=np.asarray(ft,float);fy=np.maximum(np.asarray(fy,float),0.)
    result=dict(rna_peak_shape_pass=False,rna_peak_shape_correlation=0.,
                rna_peak_fragment_apex_rt=np.nan,rna_peak_background=0.,
                rna_peak_shape_reason='no measured diagnostic chromatographic peak',rna_peak_core_start=np.nan,rna_peak_core_end=np.nan,rna_peak_ms1_background_ceiling=np.nan,rna_peak_comparison_start=np.nan,rna_peak_comparison_end=np.nan,rna_peak_shape_stability_correlation=np.nan)
    if len(t)<3 or len(ft)<3:return result
    local=(ft>=start-.5)&(ft<=end+.5)
    ft=ft[local];fy=fy[local]
    if len(ft)<3:return result
    # Duplicate-time experiments do not create artificial peak support.
    unique,inv=np.unique(ft,return_inverse=True);values=np.zeros(len(unique));np.maximum.at(values,inv,fy);ft,fy=unique,values
    inside=(ft>=start)&(ft<=end)
    outside=~inside
    positives=fy[outside & (fy>0)]
    if not len(positives):positives=fy[fy>0]
    floor=float(np.percentile(positives,25)) if len(positives) else 0.
    result['rna_peak_background']=floor
    excess=np.maximum(fy-floor,0.)
    if not inside.any() or not np.any(excess[inside]>0):
        return dict(result,rna_peak_shape_reason='diagnostic points do not rise above the measured local positive-signal background')
    mono=gaussian_filter1d(y,1.)
    mono_local=(t>=start-.5)&(t<=end+.5)
    mono_inside=(t>=start)&(t<=end)
    mono_background=mono[mono_local&~mono_inside]
    ceiling=float(np.percentile(mono_background,95)) if len(mono_background) else 0.
    result['rna_peak_ms1_background_ceiling']=ceiling
    # Weak RNA precursor intensity is not a hard identity gate. Keep the
    # measured background ceiling for audit; require measured precursor mass,
    # native peak detection, diagnostic background and coelution below.
    ix=int(np.argmin(abs(t-apex)));left=right=ix
    while left>0 and t[left-1]>=start and mono[left-1]>=mono[ix]*.5:left-=1
    while right+1<len(t) and t[right+1]<=end and mono[right+1]>=mono[ix]*.5:right+=1
    dt=float(np.median(np.diff(ft)))
    core_left=float(t[max(0,left-1)])-dt;core_right=float(t[min(len(t)-1,right+1)])+dt
    fragment=gaussian_filter1d(excess,1.)
    peak=int(np.flatnonzero(inside)[np.argmax(fragment[inside])]);prt=float(ft[peak]);result['rna_peak_fragment_apex_rt']=prt
    # No translation/lag alignment. A tail retains its own earlier/later apex.
    observed=np.interp(ft[inside],t,mono);observed=np.maximum(observed-np.percentile(observed,10),0.)
    measured=fragment[inside];measured=np.maximum(measured-np.percentile(measured,10),0.)
    corr=float(np.corrcoef(observed,measured)[0,1]) if np.std(observed)>0 and np.std(measured)>0 else 0.
    result.update(rna_peak_shape_correlation=corr,rna_peak_core_start=core_left,rna_peak_core_end=core_right)
    if not core_left<=prt<=core_right:
        return dict(result,rna_peak_shape_reason='diagnostic peak apex belongs outside the MS1 peak core; residual tail cannot establish ownership')
    if not np.isfinite(corr) or corr<float(min_correlation):
        return dict(result,rna_peak_shape_reason='unshifted diagnostic and MS1 chromatographic peak shapes disagree')
    return dict(result,rna_peak_shape_pass=True,rna_peak_shape_reason='independent diagnostic peak rises above local background and coelutes with MS1 without RT shifting')


"""Local comparison for an oversized MS1 detection window, without RT shifting."""
import numpy as np
from scipy.ndimage import gaussian_filter1d


def _local_peak_fallback(previous,t,y,ft,fy,apex,start,end,min_correlation=.6):
    if previous['rna_peak_shape_pass'] or 'background' in previous['rna_peak_shape_reason']:
        return previous
    t=np.asarray(t,float); y=np.asarray(y,float)
    ft=np.asarray(ft,float); fy=np.asarray(fy,float)
    if len(t)<3 or len(ft)<3:return previous
    local=(ft>=start-.5)&(ft<=end+.5);ft=ft[local];fy=fy[local]
    unique,inv=np.unique(ft,return_inverse=True);values=np.zeros(len(unique));np.maximum.at(values,inv,fy);ft,fy=unique,values
    if len(ft)<3:return previous
    mono=gaussian_filter1d(np.maximum(y,0.),1.)
    ix=int(np.argmin(abs(t-apex)))
    baseline=float(np.percentile(mono[abs(t-apex)<=.5],10))
    half=baseline+.5*max(float(mono[ix])-baseline,0.)
    a=b=ix
    while a>0 and t[a-1]>=start and mono[a-1]>=half:a-=1
    while b+1<len(t) and t[b+1]<=end and mono[b+1]>=half:b+=1
    dt=float(np.median(np.diff(ft)))
    width=max(float(t[b]-t[a]),2*float(np.median(np.diff(t))))
    left=max(float(start),float(t[a])-width*.5-dt)
    right=min(float(end),float(t[b])+width*.5+dt)
    inside=(ft>=left)&(ft<=right)
    if np.count_nonzero(inside)<4:return previous
    # This fallback addresses a detector window wider than the isolated lobe.
    # It does not weaken the existing check on compact isolated windows.
    if end-start<=2*(right-left):return previous
    fragment=gaussian_filter1d(np.maximum(fy-previous['rna_peak_background'],0.),1.)
    observed=np.interp(ft[inside],t,mono);measured=fragment[inside]
    def correlation(values):
        return float(np.corrcoef(observed,values)[0,1]) if np.std(observed)>0 and np.std(values)>0 else 0.
    corr=correlation(measured)
    peak=int(np.flatnonzero(inside)[np.argmax(measured)])
    core_left=float(t[max(0,a-1)])-dt;core_right=float(t[min(len(t)-1,b+1)])+dt
    # Removing one acquired diagnostic point must not manufacture agreement.
    # This is a stability check on a proposed rescue, not a minimum intensity.
    perturbed=fy.copy();ids=np.flatnonzero(inside)
    perturbed[ids[np.argmax(fy[inside])]]=previous['rna_peak_background']
    robust=correlation(gaussian_filter1d(np.maximum(perturbed-previous['rna_peak_background'],0.),1.)[inside])
    if not (np.isfinite(corr) and np.isfinite(robust) and corr>=min_correlation and robust>=min_correlation and core_left<=ft[peak]<=core_right):
        return previous
    return dict(previous,rna_peak_shape_pass=True,rna_peak_shape_correlation=corr,
        rna_peak_fragment_apex_rt=float(ft[peak]),rna_peak_core_start=core_left,rna_peak_core_end=core_right,
        rna_peak_comparison_start=left,rna_peak_comparison_end=right,rna_peak_shape_stability_correlation=robust,
        rna_peak_shape_reason='background-subtracted local MS1 lobe and diagnostic coelute in an oversized detector window; agreement survives removal of strongest diagnostic point')


def peak_ownership(t,y,ft,fy,apex,start,end,min_correlation=.6):
    original=_whole_window_ownership(t,y,ft,fy,apex,start,end,min_correlation)
    return _local_peak_fallback(original,t,y,ft,fy,apex,start,end,min_correlation)
