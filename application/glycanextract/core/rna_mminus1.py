"""RNA-only, background-qualified MS1 M-1 admission; no Fuc exemptions."""
from pathlib import Path
import csv,math
import numpy as np

def settings(method):
    method.setdefault('rna_mminus1_ratio_max',.01)
    method.setdefault('rna_mminus1_background_sigma',3.)
    method.setdefault('rna_mminus1_consecutive_scans',3)
    limit=float(method['rna_mminus1_ratio_max']);sigma=float(method['rna_mminus1_background_sigma'])
    count=int(method['rna_mminus1_consecutive_scans'])
    if not math.isfinite(limit) or not 0<=limit<=1:raise ValueError('RNA M-1/M limit must be in [0,1]')
    if not math.isfinite(sigma) or sigma<0 or count<1:raise ValueError('Invalid RNA M-1 background/scan settings')
    return limit,sigma,count

def _core_interval(row,times,mono):
    """Use identity coelution coordinates, never wider quantitative/display bounds."""
    start=float(row.peak_start_rt);end=float(row.peak_end_rt);apex=float(row.rt)
    try:
        a=float(row.get('rna_peak_core_start',math.nan))
        b=float(row.get('rna_peak_core_end',math.nan))
    except (TypeError,ValueError):
        a=b=math.nan
    if math.isfinite(a) and math.isfinite(b) and a<=apex<=b and b>a:
        return max(start,a),min(end,b)
    # DDA/older rows may not carry the DIA ownership coordinates. Apply the
    # same MS1 half-height core definition used by RNA peak ownership, anchored
    # to the detected identity apex and bounded by its original detection lobe.
    from scipy.ndimage import gaussian_filter1d
    smooth=gaussian_filter1d(np.maximum(np.asarray(mono,float),0.),1.)
    lo=int(np.searchsorted(times,start-1e-9,'left'))
    hi=int(np.searchsorted(times,end+1e-9,'right'))
    if hi<=lo:return max(start,apex),min(end,apex)
    p=int(np.clip(np.argmin(abs(times-apex)),lo,hi-1));left=right=p
    half=.5*float(smooth[p])
    while left>lo and smooth[left-1]>=half:left-=1
    while right+1<hi and smooth[right+1]>=half:right+=1
    return max(start,float(times[max(lo,left-1)])),min(end,float(times[min(hi-1,right+1)]))


def filter_frame(frame,mzml,method):
    from .pipeline import load_ms1,_trace,C13
    from .near_mass_filter import _AUDIT_PATH
    limit,sigma,count=settings(method)
    if frame.empty:return frame.copy()
    rt,scans=load_ms1(mzml,None if method.get('full_rt',True) else float(method.get('rt_min',0)),None if method.get('full_rt',True) else float(method.get('rt_max',60)))
    ppm=float(method.get('ms1_mass_error_ppm',method.get('ppm',10)))
    traces={};rows=[];keep=[]
    for i,r in frame.iterrows():
        target=float(r.theoretical_mz);minus_target=target-C13/int(r.charge)
        for mz in (target,minus_target):
            if mz not in traces:traces[mz]=_trace(scans,mz,ppm,'centroid_sum')[0]
        # Only the actual identity coelution core can supply M-1/M evidence.
        # Preserve the original background sampling and all decision thresholds.
        identity_start=float(r.peak_start_rt);identity_end=float(r.peak_end_rt)
        identity_left=int(np.searchsorted(rt,identity_start-1e-9,'left'))
        identity_right=int(np.searchsorted(rt,identity_end+1e-9,'right'))
        start,end=_core_interval(r,rt,traces[target])
        left=int(np.searchsorted(rt,start-1e-9,'left'));right=int(np.searchsorted(rt,end+1e-9,'right'))
        minus=traces[minus_target][left:right];mono=traces[target][left:right]
        mmax=float(np.max(mono,initial=0.));xmax=float(np.max(minus,initial=0.));ratio=xmax/mmax if mmax>0 else math.inf if xmax>0 else math.nan
        flank=max(identity_end-identity_start,.15);ol=int(np.searchsorted(rt,identity_start-flank,'left'));orr=int(np.searchsorted(rt,identity_end+flank,'right'))
        flanks=np.r_[traces[minus_target][ol:identity_left],traces[minus_target][identity_right:orr]]
        baseline=float(np.median(flanks)) if len(flanks) else 0.
        noise=max(1.,1.4826*float(np.median(abs(flanks-baseline)))) if len(flanks) else 1.
        above=minus>baseline+sigma*noise;longest=current=0
        for v in above:current=current+1 if v else 0;longest=max(longest,current)
        excluded=bool(len(mono)>0 and xmax>limit*mmax and longest>=count)
        if not excluded:keep.append(i)
        rows.append(dict(code=str(r.code),charge=int(r.charge),rt=float(r.rt),check_start_rt=start,check_end_rt=end,theoretical_mz=target,m_minus1_target_mz=minus_target,ms1_ppm=ppm,m_max=mmax,m_minus1_max=xmax,ratio=ratio,max_ratio=limit,baseline=baseline,noise=noise,background_sigma=sigma,background_threshold=baseline+sigma*noise,required_consecutive_scans=count,longest_consecutive_scans=longest,excluded=excluded,near_mass_exemption=False))
    if _AUDIT_PATH is not None:
        path=Path(_AUDIT_PATH).with_name('RNA_Mminus1_Audit.csv')
        with path.open('w',newline='',encoding='utf-8-sig') as f:
            writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
    result=frame.loc[keep].copy().reset_index(drop=True)
    # Keep read-only evidence for direct API callers as well as worker jobs.
    result.attrs['rna_mminus1_audit']=rows
    print('RNA_MMINUS1_FILTER',len(frame)-len(result),'excluded /',len(frame),'limit',limit,'background_sigma',sigma,'consecutive_scans',count,flush=True)
    return result
