"""RNA diagnostic existence: shared strict single-scan admission/display gate."""
import math

def has_qualified_diagnostic(scan,target,ppm,relative=.001,mode='DIA'):
    from .rna_chromatographic_identity import diagnostic_signal
    search=max(100.,float(ppm)) if str(mode).upper()=='DIA' else float(ppm)
    signal,mz=diagnostic_signal(scan,float(target),float(ppm),max(.001,float(relative)),search)
    error=(float(mz)-float(target))/float(target)*1e6
    return bool(signal>0 and math.isfinite(error) and abs(error)<=float(ppm))

def qualified_measurement(scan,target,ppm,relative=.001,precursor_ppm=20.,mode='DIA',candidates=None):
    from .rna_weighted_mass import scan_product
    value=scan_product(scan,float(target),[] if candidates is None else candidates,float(ppm),max(.001,float(relative)),float(precursor_ppm),use_full_peak_intensity=str(mode).upper()=='DIA')
    passed=bool(value['present'] and value['pass_without_mass'] and math.isfinite(value['error_ppm']) and abs(value['error_ppm'])<=float(ppm))
    return dict(value,qualified=passed)
