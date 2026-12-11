"""One exact score comparison for GUI, batch, and Final exports."""
import pandas as pd
import numpy as np


def score_mask(values, threshold, operator, *, glycan=False):
    scores = pd.to_numeric(values, errors='coerce')
    cutoff = float(threshold)
    if glycan:
        scores = scores.round(2)
        cutoff = np.round(cutoff, 2)
    comparisons = {
        '>': scores > cutoff,
        '>=': scores >= cutoff,
        '<': scores < cutoff,
        '<=': scores <= cutoff,
        '=': scores == cutoff,
        '!=': scores != cutoff,
    }
    if operator not in comparisons:
        raise ValueError(f'Unsupported score comparison: {operator}')
    return comparisons[operator] & scores.notna()


def verify_scores(values, threshold, operator, *, glycan=False):
    mask = score_mask(values, threshold, operator, glycan=glycan)
    if not bool(mask.all()):
        raise ValueError(f'Export contains records outside Score {operator} {threshold}; export stopped.')


def filter_features(pool, status_index=3, search='', rules=(), ms2_status=None, *, glycan=False):
    """Apply the same candidate-level filters before GUI and batch exports."""
    sub = pool
    if status_index < 3 and 'acceptance_status' in sub:
        sub = sub.loc[sub.acceptance_status == ('Accepted','Review','Ambiguous')[status_index]]
    query = str(search).strip()
    if query:
        mask = pd.Series(False, index=sub.index)
        for key in ('code','library_name'):
            if key in sub:
                mask |= sub[key].astype(str).str.contains(query, case=False, regex=False, na=False)
        sub = sub.loc[mask]
    if any(key=='_ms2_display' for key,_,_ in rules):
        sub = sub.copy()
        if ms2_status is None:
            sub['_ms2_display'] = sub['ms2_matched_scans'].fillna(0).astype(int).map(lambda x:'√' if x>0 else '×')
        else:
            sub['_ms2_display'] = sub.apply(ms2_status, axis=1)
    for key, operator, value in rules:
        if key not in sub:
            continue
        series = sub[key]
        if glycan and key in ('quant_rt_start', 'quant_rt_end'):
            from glycanextract.core.result_metrics import glycan_integration_bounds
            start, end = glycan_integration_bounds(sub)
            series = start if key == 'quant_rt_start' else end
        is_glycan_score = glycan and key == 'score'
        if is_glycan_score and operator in ('contains', 'text=', 'text!='):
            series = pd.to_numeric(series, errors='coerce').round(2).map(
                lambda v: f'{v:.2f}' if pd.notna(v) else '')
        if operator=='contains':
            mask = series.astype(str).str.contains(value, case=False, regex=False, na=False)
        elif operator in ('text=','text!='):
            mask = series.astype(str).str.casefold()==value.casefold()
            if operator=='text!=':
                mask = ~mask
        else:
            numbers = pd.to_numeric(series, errors='coerce')
            mask = score_mask(numbers, float(value), operator, glycan=is_glycan_score)
        sub = sub.loc[mask]
    return sub
