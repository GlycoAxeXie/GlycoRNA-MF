"""RNA diagnostic EICs and local coelution evidence; no quantitative formulas.

Profile spectra use inclusive-window summed signal, consistent with MS1's
centroid_sum extraction. This is a diagnostic EIC intensity, not molecular
Volume or a calibrated spectral area. Base-peak comparison uses the same
window-sum definition on profile data. All thresholds are generic and audited.
"""
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter1d
from scipy.signal import find_peaks


def diagnostic_signal(scan,target,ppm=20.,relative=.001,search_ppm=None):
    """Extract a complete diagnostic product peak for a single MS2 scan.

    For DIA, ``search_ppm`` may be wider than the final acceptance tolerance.
    The returned mass is the measured local-peak centroid (profile) or centroid
    m/z (centroided data); final acceptance is performed from the weighted
    centroid across the same isolation window and MS1 lobe.
    """
    from .rna_isotope_identity import spectral_peak
    from .rna_weighted_mass import _component
    ppm=float(ppm)
    search_ppm=max(ppm,float(search_ppm if search_ppm is not None else ppm))
    relative=max(.001,float(relative))
    key=(float(target),ppm,relative,search_ppm)
    cache=getattr(scan,'_rna_signal_cache',{})
    if key in cache:return cache[key]
    mz=np.asarray(scan.mz);y=np.asarray(scan.intensity)
    if not len(mz) or not len(y) or not np.any(y>0) or not np.isfinite(target):
        return 0.,float(target)
    if search_ppm<=ppm:
        # Unchanged strict-window behavior for DDA and other non-DIA callers.
        mask=np.abs(mz-float(target))<=float(target)*ppm*1e-6
        signal=float(y[mask].sum())
        k=int(np.argmax(y));reference=float(y[k])
        if scan.is_profile:
            from .rna_isotope_identity import window_sum
            reference=window_sum(mz,y,float(mz[k]),ppm)
        if signal<=0 or reference<=0 or signal<=reference*relative:
            result=(0.,float(target))
        else:
            result=(signal,float(np.dot(mz[mask],y[mask])/signal))
    else:
        peak=spectral_peak(mz,y,float(target),ppm,scan.is_profile)
        if not peak['present']:
            peak=spectral_peak(mz,y,float(target),search_ppm,scan.is_profile)
        if not peak['present']:
            result=(0.,float(target))
        else:
            i=int(np.argmin(abs(mz-float(peak['mz']))))
            component=_component(scan,i)
            k=int(np.argmax(y))
            if scan.is_profile:
                from .rna_isotope_identity import window_sum
                reference=window_sum(mz,y,float(mz[k]),ppm)
            else:
                reference=float(y[k])
            fraction=float(component['signal'])/reference if reference>0 else 0.
            result=(float(component['signal']),float(component['mz'])) if fraction>relative else (0.,float(target))
    cache[key]=result
    scan._rna_signal_cache=cache
    return result


def local_support(t,y,ft,fy,apex,start,end):
    """Compare independently measured diagnostic maxima to a detected MS1 lobe.

    Require >=3 positive MS2 points, a real local diagnostic maximum with
    >=20% prominence, unshifted or bounded-lag Pearson r>=0.75 (and unshifted r>=0.25),
    and apex separation <=3 MS2 cycles + 1/2 MS1 FWHM. No global strongest-peak restriction; multiple RTs survive.
    """
    t=np.asarray(t,float);y=np.asarray(y,float);ft=np.asarray(ft,float);fy=np.asarray(fy,float)
    empty=dict(rna_ms2_shape_pass=False,rna_ms2_shape_correlation=0.,rna_ms2_unshifted_correlation=0.,rna_ms2_lag_aligned_correlation=0.,rna_ms2_fragment_apex_rt=np.nan,
               rna_ms2_apex_delta_min=np.nan,rna_ms2_allowed_delta_min=np.nan,rna_ms2_shape_reason='insufficient diagnostic support')
    if len(t)<5 or len(ft)<5:return empty
    a=int(np.argmin(abs(t-apex)));sm=gaussian_filter1d(y,1.)
    left=right=a
    while left>0 and sm[left-1]>=sm[a]*.5:left-=1
    while right<len(t)-1 and sm[right+1]>=sm[a]*.5:right+=1
    dt=float(np.median(np.diff(ft)))
    allowed=3*dt+float(t[right]-t[left])*.5
    in_ms1=(ft>=start)&(ft<=end)
    if np.count_nonzero(in_ms1)<5 or np.count_nonzero(fy[in_ms1]>0)<3:return empty
    fs=gaussian_filter1d(fy,1.)
    local=fs[in_ms1];floor=float(np.percentile(local,10))
    peaks,props=find_peaks(fs,prominence=max(float(local.max()-floor)*.20,np.finfo(float).eps))
    peaks=[int(p) for p in peaks if start<=ft[p]<=end and abs(ft[p]-apex)<=allowed]
    if not peaks:
        p=int(np.flatnonzero(in_ms1)[np.argmax(local)])
        return dict(empty,rna_ms2_fragment_apex_rt=float(ft[p]),rna_ms2_apex_delta_min=abs(float(ft[p])-apex),rna_ms2_allowed_delta_min=allowed,rna_ms2_shape_reason='diagnostic apex does not align with MS1')
    # Correlate over the actual MS1 lobe, keeping zeros and the native RT grid.
    x=np.interp(ft[in_ms1],t,sm);v=fs[in_ms1]
    x=np.maximum(x-np.percentile(x,10),0);v=np.maximum(v-np.percentile(v,10),0)
    zero_corr=float(np.corrcoef(x,v)[0,1]) if np.std(x)>0 and np.std(v)>0 else 0.
    p=min(peaks,key=lambda p:abs(ft[p]-apex))
    aligned=np.interp(ft[in_ms1]+apex-ft[p],t,sm)
    aligned=np.maximum(aligned-np.percentile(aligned,10),0)
    corr=float(np.corrcoef(aligned,v)[0,1]) if np.std(aligned)>0 and np.std(v)>0 else 0.
    aligned_corr=corr
    corr=max(zero_corr,aligned_corr)
    passed=bool(np.isfinite(corr) and corr>=.75 and zero_corr>=.25)
    return dict(rna_ms2_shape_pass=passed,rna_ms2_shape_correlation=corr,rna_ms2_unshifted_correlation=zero_corr,rna_ms2_lag_aligned_correlation=aligned_corr,rna_ms2_fragment_apex_rt=float(ft[p]),rna_ms2_apex_delta_min=abs(float(ft[p])-apex),rna_ms2_allowed_delta_min=allowed,rna_ms2_shape_reason='local diagnostic peak coelutes' if passed else 'diagnostic and MS1 peak shapes disagree')


def add_chromatographic_evidence(df,scans,mzml,method):
    from .pipeline import load_ms1,_trace
    from .diagnostics import MS2Index
    index=scans if isinstance(scans,MS2Index) else MS2Index(scans)
    t,ms1=load_ms1(mzml,None if method.get('full_rt',True) else method.get('rt_min'),None if method.get('full_rt',True) else method.get('rt_max'),None if method.get('full_mz',True) else method.get('mz_min'),None if method.get('full_mz',True) else method.get('mz_max'))
    from .dia_selection import select_dia_scan,window_key
    trace_cache={};fragment_cache={};records=[]
    mode=str(method.get('ms2_mode','DDA')).upper()
    ppm=float(method.get('ms2_fragment_ppm',20));precppm=float(method.get('ms2_precursor_ppm',20))
    relative=max(.001,float(method.get('ms2_min_relative_intensity_pct',.1))/100)
    search_ppm=max(100.,ppm) if mode=='DIA' else ppm
    for n,(_,row) in enumerate(df.iterrows()):
        target=float(row.theoretical_mz);z=int(row.charge);product=float(row.rna_product_theoretical_mz)
        if target not in trace_cache:trace_cache[target]=_trace(ms1,target,float(method.get('ms1_mass_error_ppm',10)))[0]
        selected=None
        if mode=='DIA':
            selected=select_dia_scan(index,float(row.rt),target,float(method.get('dia_ms2_window_sec',10)),
                lambda scan:diagnostic_signal(scan,product,ppm,relative,search_ppm)[0]>0)
            selected_key=window_key(selected) if selected is not None else None
            eligible=[scan for scan in index.timed if selected_key is not None and window_key(scan)==selected_key]
        else:
            eligible=[]
            for scan in index.timed:
                ok=(scan.precursor_mz is not None and abs(scan.precursor_mz-target)<=target*precppm*1e-6 and scan.selected_charge in (None,z))
                if ok:eligible.append(scan)
        key=(target,z,product,window_key(selected) if selected is not None else None)
        if key not in fragment_cache:
            ft=np.asarray([scan.rt for scan in eligible])
            fy=np.asarray([diagnostic_signal(scan,product,ppm,relative,search_ppm)[0] for scan in eligible])
            # Multiple MS2 experiments at identical RT must not distort dt.
            if len(ft) and np.any(np.diff(ft)==0):
                unique,inv=np.unique(ft,return_inverse=True);sums=np.zeros(len(unique));np.maximum.at(sums,inv,fy);ft,fy=unique,sums
            fragment_cache[key]=(ft,fy)
        ft,fy=fragment_cache[key]
        record=local_support(t,trace_cache[target],ft,fy,float(row.rt),float(row.peak_start_rt),float(row.peak_end_rt))
        record['rna_ms2_extraction']='full_local_peak_centroid' if mode=='DIA' else ('profile_window_sum' if any(getattr(scan,'is_profile',False) for scan in eligible) else 'centroid_window_sum')
        records.append(record)
        if n%500==0:print('RNA_SHAPE_EVIDENCE',n+1,'/',len(df),flush=True)
    out=df.copy()
    out['rna_min_isotope_cosine_for_assignment']=float(method.get('rna_min_isotope_cosine_for_assignment',.90))
    if records:
        for k in records[0]:out[k]=[x[k] for x in records]
    return out
