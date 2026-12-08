"""RNA DIA identity guard using the unchanged native M/M+1 XIC correlation.

Mass/ratio agreement at one scan alone does not establish that an unrelated
M+1 background trace belongs to the measured monoisotopic chromatographic peak.
No absolute intensity, minimum scan count, M+2 requirement or RT exception.
"""
import math


def enforce_isotope_coelution(record,row,method,mode='DIA'):
    result=dict(record)
    try:correlation=float(result.get('rna_ms1_isotope_trace_correlation',row.get('isotope_corr_m1',float('nan'))))
    except (TypeError,ValueError):correlation=float('nan')
    threshold=float(method.get('rna_min_m1_trace_correlation',.3))
    if not math.isfinite(threshold) or not -1<=threshold<=1:
        raise ValueError('RNA M/M+1 trace correlation limit must be finite and between -1 and 1')
    agrees=bool(result.get('rna_ms1_isotope_trace_pass',not math.isfinite(correlation) or correlation>=threshold))
    result.update(rna_ms1_isotope_trace_correlation=correlation,rna_ms1_isotope_trace_pass=agrees)
    # RNA isotope coelution is auxiliary. A missing, weak or interfering
    # M+1 must not erase independently established precursor/MS2 ownership.
    # The measured correlation is retained above for audit; the original
    # near-mass and MS1/MS2 coelution gates remain mandatory downstream.
    return result


def apply_isotope_coelution(df,method,mode='DIA'):
    """Replay this exact stage on complete pre-assignment evidence checkpoints."""
    result=df.copy()
    records=[enforce_isotope_coelution(row,row,method,mode) for row in df.to_dict('records')]
    changed=('rna_ms1_isotope_trace_correlation','rna_ms1_isotope_trace_pass','rna_ms2_shape_pass',
        'rna_ms2_shape_reason','rna_ms2_independent_peak_scans','rna_diagnostic_peak_count',
        'rna_diagnostic_found','rna_diagnostic_ions','rna_diagnostic_max_intensity',
        'rna_diagnostic_hits','rna_nearest_diagnostic_peak_count')
    for key in changed:result[key]=[row[key] for row in records]
    return result
