"""RNA-only optional isotope evidence; no scores, formulas, or quantitation."""
import numpy as np
from .rna_isotope_identity import spectral_peak
from .pipeline import C13


def precursor_admission(signal,observed,target,ppm,left,right):
    y=np.asarray(signal)[left:right+1];mz=np.asarray(observed)[left:right+1]
    valid=(y>0)&np.isfinite(mz)&(np.abs(mz-target)<=target*ppm*1e-6)
    return bool(valid.any()),'measured RNA precursor within configured ppm' if valid.any() else 'no measured RNA precursor within configured ppm',int(valid.sum())


def optional_precursor_evidence(t,ms1,indices,target,z,ppm,profile,method,apex):
    """Resolved precursor is mandatory; usable M+1 is auxiliary.

    A weak/missing M+1 never fails admission. When both local maxima are
    observed, test native spacing; correlate only paired measured scans so
    isotope dropout is not silently converted to contrary evidence.
    """
    mono=[];paired=[];usable=[]
    tol=float(method.get('spacing_tolerance_mz',.0015))+target*float(method.get('spacing_tolerance_ppm',15))*1e-6
    for i in indices:
        _,mz,y=ms1[i]
        m=spectral_peak(mz,y,target,ppm,profile,min_prominence_fraction=0.)
        if not m['present']:continue
        mono.append(i)
        m1=spectral_peak(mz,y,target+C13/z,ppm,profile,min_prominence_fraction=0.)
        if m1['present']:
            paired.append((i,m,m1))
            if abs(m1['mz']-m['mz']-C13/z)<=tol:usable.append((i,m,m1))
    spacing=not paired or bool(usable)
    correlation=float('nan');coelution=True
    if len(usable)>=3:
        x=np.array([m['height'] for _,m,_ in usable]);y=np.array([m1['height'] for _,_,m1 in usable])
        if np.std(x)>0 and np.std(y)>0:
            correlation=float(np.corrcoef(x,y)[0,1])
            coelution=bool(np.isfinite(correlation) and correlation>=float(method.get('rna_min_m1_trace_correlation',.3)))
    # Optional M+1 disagreement is reported, not promoted to a hard gate.
    # Mandatory precursor mass, independent-source and MS2 guards remain.
    passed=bool(mono)
    reason=('no resolved RNA precursor within configured ppm' if not mono else
            'resolved precursor; adjacent isotope signal fails native spacing and is not assigned as M+1' if not spacing else
            'resolved precursor; noncoeluting M+1 is auxiliary/interference evidence only' if not coelution else
            'resolved precursor; available isotope spacing/coelution consistent' if usable else
            'resolved precursor; M+1 unavailable, independent MS2 confirmation required')
    return dict(rna_ms1_quality_pass=passed,rna_ms1_quality_reason=reason,
        rna_ms1_spectral_pass=bool(mono),rna_ms1_spectral_peak_scans=len(mono),
        rna_isotope_support_scans=len(usable),rna_required_isotope_count=1,
        rna_m1_ratio_to_theory=float('nan'),rna_m1_core_ratio_to_theory=float('nan'),
        rna_m2_ratio_to_theory=float('nan'),rna_ms1_identity_cosine=float('nan'),
        rna_ms1_isotope_trace_correlation=correlation,rna_ms1_isotope_trace_pass=coelution)
