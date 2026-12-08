"""MS1 candidate eligibility from measured complete isotope envelopes.

A measured M is required; M+1 is optional, with no fixed abundance relationship.
No mandatory S/N or high trace-correlation cutoff is applied to candidates.
Legacy diagnostic helpers are kept separate from candidate eligibility.
"""
import numpy as np
from scipy.ndimage import gaussian_filter1d


def longest_run(mask):
    best=current=0
    for v in mask:
        current=current+1 if v else 0;best=max(best,current)
    return best


def noise_estimate(t,y,apex,start,end):
    t=np.asarray(t);y=np.maximum(np.asarray(y,float),0.)
    background=(abs(t-apex)<=max(1.,2*(end-start))) & ~((t>=start)&(t<=end))
    values=y[background]
    if len(values)<5:values=y
    base=float(np.median(values)) if len(values) else 0.
    positive=values[values>base]
    # Keep a nonzero empirical floor when zero-filled EICs make MAD zero.
    noise=max(1.,float(1.4826*np.median(abs(values-base))) if len(values) else 1.,
              float(np.percentile(positive-base,25)) if len(positive) else 0.)
    return base,noise


def trace_quality(t,y,apex,start,end):
    t=np.asarray(t);y=np.asarray(y,float);base,noise=noise_estimate(t,y,apex,start,end)
    sm=gaussian_filter1d(np.maximum(y-base,0),1.)
    p=int(np.argmin(abs(t-apex)));a=b=p
    while a>0 and t[a-1]>=start and sm[a-1]>=sm[p]*.5:a-=1
    while b<len(t)-1 and t[b+1]<=end and sm[b+1]>=sm[p]*.5:b+=1
    core=(t>=t[max(0,a-1)])&(t<=t[min(len(t)-1,b+1)])&(t>=start)&(t<=end)
    above=(y[core]>base+noise)
    snr=(float(np.max(y[core]))-base)/noise if core.any() else 0.
    return dict(snr=snr,run=longest_run(above),occupancy=float(np.mean(above)) if len(above) else 0.,base=base,noise=noise,core=core)


def isotope_trace_quality(t,traces,theory,apex,start,end):
    """Locate measured M scans, with no mandatory M+1 or theoretical ratio."""
    t=np.asarray(t);ys=np.maximum(np.asarray(traces,float),0.)
    valid=(t>=start)&(t<=end)&(ys[0]>0)
    ids=tuple(int(i) for i in np.flatnonzero(valid))
    return dict(rna_ms1_quality_pass=bool(ids),
        rna_ms1_quality_reason='measured precursor; optional isotope evidence evaluated independently',
        rna_m1_ratio_to_theory=np.nan,rna_m1_core_ratio_to_theory=np.nan,
        rna_m2_ratio_to_theory=np.nan,rna_isotope_support_scans=0,
        _rna_isotope_valid_scan_indices=ids)
