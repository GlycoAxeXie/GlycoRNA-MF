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
        # Freeze the original identity lobe: later MS2 integration must not
        # expand this window or trigger a second identity veto.
        start=float(r.peak_start_rt);end=float(r.peak_end_rt)
        left=int(np.searchsorted(rt,start-1e-9,'left'));right=int(np.searchsorted(rt,end+1e-9,'right'))
        minus=traces[minus_target][left:right];mono=traces[target][left:right]
        mmax=float(np.max(mono,initial=0.));xmax=float(np.max(minus,initial=0.));ratio=xmax/mmax if mmax>0 else math.inf if xmax>0 else math.nan
        flank=max(end-start,.15);ol=int(np.searchsorted(rt,start-flank,'left'));orr=int(np.searchsorted(rt,end+flank,'right'))
        flanks=np.r_[traces[minus_target][ol:left],traces[minus_target][right:orr]]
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
