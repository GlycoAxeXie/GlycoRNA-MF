"""Load native candidate tables and recover Glycan integration metadata."""
import json
from pathlib import Path

import numpy as np
import pandas as pd


def read_candidates(path, mode, *, include_baseline=False):
    options = dict(dtype={'code': str}, low_memory=False)
    if mode != 'Glycan':
        return pd.read_csv(path, **options)

    # Preserve the original floats for RT identity, integration limits and rounding ties.
    fields = ('rt', 'peak_start_rt', 'peak_end_rt', 'quant_rt_start', 'quant_rt_end', 'score')
    def number(value):
        return float(value) if value else np.nan
    frame = pd.read_csv(path, converters=dict.fromkeys(fields, number), **options)
    audit = Path(path).with_name('final_boundaries.json')
    if audit.is_file() and (include_baseline or '_final_boundary' not in frame):
        changed = json.loads(audit.read_text(encoding='utf-8'))['changed']
        lookup = {(str(r['code']), int(r['charge']), float(r['rt'])): r for r in changed}
        matches = [lookup.get(key) for key in frame[['code', 'charge', 'rt']].itertuples(index=False, name=None)]
        frame['_final_boundary'] = [r is not None for r in matches]
        if include_baseline:
            frame['_final_baseline'] = matches
    return frame
