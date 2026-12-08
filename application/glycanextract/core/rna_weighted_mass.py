"""RNA product mass accuracy from intensity-weighted measured peak centroids.

Across the MS1 lobe, same-window MS2 spectra contribute full independent
profile peaks. Final acceptance uses the configured fragment ppm; the wider
100-ppm local search locates a whole profile peak without clipping its centroid
to the acceptance window. No mass correction or quantitative integration.
"""
import numpy as np
from .rna_isotope_identity import spectral_peak, product_scan_evidence, window_sum


def _component(scan,index):
    mz=np.asarray(scan.mz);y=np.asarray(scan.intensity)
    if not scan.is_profile:
        return dict(mz=float(mz[index]),signal=float(y[index]),height=float(y[index]))
    # Complete contiguous local peak, bounded by measured zeros and a local
    # spectral neighbourhood. All masses and intensities remain uncorrected.
    radius=max(.05,float(mz[index])*300e-6)
    a=b=int(index)
    while a>0 and y[a-1]>0 and mz[index]-mz[a-1]<=radius:a-=1
    while b+1<len(y) and y[b+1]>0 and mz[b+1]-mz[index]<=radius:b+=1
    xx=mz[a:b+1];yy=np.maximum(y[a:b+1],0.)
    signal=float(yy.sum())
    return dict(mz=float(np.dot(xx,yy)/signal) if signal>0 else float(mz[index]),signal=signal,height=float(y[index]))


def scan_product(scan,target,candidates,ppm=20.,relative=.001,precursor_ppm=20.,use_full_peak_intensity=False):
    relative=.001
    key=(float(target),float(ppm),float(relative),float(precursor_ppm),bool(use_full_peak_intensity))
    cache=getattr(scan,'_rna_weighted_products',{})
    if key in cache:return cache[key]
    search_ppm=max(100.,float(ppm))
    # Preserve an independently resolved in-window component when present;
    # a stronger neighbouring product outside tolerance must not replace it.
    peak=spectral_peak(scan.mz,scan.intensity,target,float(ppm),scan.is_profile)
    if not peak['present']:
        peak=spectral_peak(scan.mz,scan.intensity,target,search_ppm,scan.is_profile)
    empty=dict(present=False,signal=0.,mz=np.nan,error_ppm=np.nan,relative_intensity=0.,aliases=[],pass_without_mass=False)
    if not peak['present']:
        cache[key]=empty;scan._rna_weighted_products=cache;return empty
    i=int(np.argmin(abs(np.asarray(scan.mz)-peak['mz'])))
    component=_component(scan,i)
    # Preserve the existing narrow-window intensity calculation for DDA.
    # DIA opts into the complete measured component so a per-scan mass drift
    # cannot zero a real fragment before the feature-level weighted ppm gate.
    references=getattr(scan,'_rna_weighted_relative_bases',{})
    ref=references.get(float(ppm))
    if ref is None:
        if len(scan.intensity):
            k=int(np.argmax(scan.intensity))
            ref=window_sum(scan.mz,scan.intensity,float(scan.mz[k]),float(ppm)) if scan.is_profile else float(scan.intensity[k])
        else:ref=0.
        references[float(ppm)]=ref
        scan._rna_weighted_relative_bases=references
    if use_full_peak_intensity:
        fraction=float(component['signal'])/float(ref) if ref and ref>0 else 0.
    else:
        target_signal=window_sum(scan.mz,scan.intensity,target,float(ppm))
        fraction=target_signal/ref if ref and ref>0 else 0.
    # Query alias identity at the measured centroid: a genuine isotope of a
    # lower fragment must not become a new RNA simply through averaging.
    aliases=product_scan_evidence(scan,component['mz'],candidates,float(ppm),float(relative),float(precursor_ppm))['aliases']
    result=dict(present=True,signal=component['signal'],mz=component['mz'],error_ppm=(component['mz']-target)/target*1e6,
                relative_intensity=fraction,aliases=aliases,pass_without_mass=bool(fraction>max(.001,float(relative)) and not aliases))
    cache[key]=result;scan._rna_weighted_products=cache;return result


def feature_product(eligible,checks,nearest,start,end,ppm):
    """Anchor scan establishes independent product presence; all valid scans
    in the same isolation-window MS1 lobe contribute to the intensity-weighted
    centroid. The final feature-level weighted ppm remains strictly bounded
    by the configured fragment tolerance.
    """
    empty=dict(passed=False,error_ppm=np.nan,weighted_mz=np.nan,scan_count=0,total_signal=0.,nearest_error_ppm=np.nan,nearest_relative_intensity=0.,reason='nearest matched MS2 has no independent diagnostic peak above relative intensity limit')
    if nearest is None:return dict(empty,reason='no precursor-window matched MS2 within RT tolerance')
    ix=next((i for i,s in enumerate(eligible) if s is nearest),None)
    if ix is None:return empty
    anchor=checks[ix]
    if not anchor['pass_without_mass']:
        reason='nearest diagnostic peak is explained by a lower-mass isotope' if anchor['aliases'] else empty['reason']
        return dict(empty,nearest_error_ppm=anchor['error_ppm'],nearest_relative_intensity=anchor['relative_intensity'],reason=reason)
    values=[e for s,e in zip(eligible,checks) if start<=s.rt<=end and e['pass_without_mass']]
    if not values:
        return dict(empty,nearest_error_ppm=anchor['error_ppm'],nearest_relative_intensity=anchor['relative_intensity'],
                    reason='no independent diagnostic product peaks inside the detected MS1 lobe')
    weight=np.asarray([e['signal'] for e in values]);errors=np.asarray([e['error_ppm'] for e in values]);masses=np.asarray([e['mz'] for e in values])
    average=float(np.dot(weight,errors)/weight.sum());mu=float(np.dot(weight,masses)/weight.sum())
    passed=bool(np.isfinite(average) and abs(average)<=float(ppm))
    return dict(passed=passed,error_ppm=average,weighted_mz=mu,scan_count=len(values),total_signal=float(weight.sum()),nearest_error_ppm=anchor['error_ppm'],nearest_relative_intensity=anchor['relative_intensity'],
                lobe_start_rt=float(start),lobe_end_rt=float(end),
                reason='same-window MS1-lobe intensity-weighted mean mass error passes' if passed else 'same-window MS1-lobe intensity-weighted mean mass error exceeds configured ppm')
