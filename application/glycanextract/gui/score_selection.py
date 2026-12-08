"""One exact score comparison for GUI, batch, and Final exports."""
import pandas as pd


def score_mask(values, threshold, operator):
    scores = pd.to_numeric(values, errors='coerce')
    cutoff = float(threshold)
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


def selected_candidate_mask(candidates, threshold, operator):
    """Preserve explicitly requested features alongside the score selection."""
    selected = score_mask(candidates['score'], threshold, operator)
    if 'additional_request' in candidates:
        selected |= candidates['additional_request'].fillna(False).astype(bool)
    return selected


def verify_scores(values, threshold, operator):
    mask = score_mask(values, threshold, operator)
    if not bool(mask.all()):
        raise ValueError(f'Export contains records outside Score {operator} {threshold}; export stopped.')


def verify_export_scores(table, candidates, threshold, operator):
    """Check exported feature IDs against the unrounded scores used for selection."""
    if table.empty:
        return
    status = table.get('Detection Status', pd.Series('', index=table.index))
    ids = table.loc[status.fillna('').eq(''), 'Feature #']
    raw_scores = candidates.set_index('feature_id')['score']
    verify_scores(raw_scores.loc[ids], threshold, operator)


def filter_features(pool, status_index=3, search='', rules=(), ms2_status=None):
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
        if operator=='contains':
            mask = series.astype(str).str.contains(value, case=False, regex=False, na=False)
        elif operator in ('text=','text!='):
            mask = series.astype(str).str.casefold()==value.casefold()
            if operator=='text!=':
                mask = ~mask
        else:
            numbers = pd.to_numeric(series, errors='coerce')
            mask = score_mask(numbers, float(value), operator)
        sub = sub.loc[mask]
    return sub
