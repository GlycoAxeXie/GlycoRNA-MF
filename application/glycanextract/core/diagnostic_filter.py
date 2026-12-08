"""Strict nine-ion display policy for the three diagnostic-ion result columns.

Other fragment ions may be used by other analyses; these columns show only
five Hex, two NeuAc and two NeuGc ions approved for reporting.
"""
import re
from .ion_labels import format_ion

APPROVED = {
    'Hex': ((163.06010, 'Hex'), (168.06552, 'HexNAc-2H2O'), (186.07608, 'HexNAc-H2O'), (204.08665, 'HexNAc'), (366.13947, 'Hex-HexNAc')),
    'NeuAc': ((274.09213, 'NeuAc-H2O'), (292.10269, 'NeuAc')),
    'NeuGc': ((290.08705, 'NeuGc-H2O'), (308.09761, 'NeuGc')),
}

def _approved(mass, family):
    try: v=float(mass)
    except (TypeError, ValueError):return None
    return next(((mz,name) for mz,name in APPROVED[family] if abs(v-mz)<0.001),None)

def filter_fragments(fragments, family):
    found=set()
    for fragment in fragments:
        a=_approved(fragment.get('theoretical_mz'),family)
        if a:found.add(a[0])
    return '; '.join(format_ion(name,mz) for mz,name in APPROVED[family] if mz in found)

def filter_diagnostic_text(value, family):
    """Handle legacy names, comma/semicolon delimiters and bracketed masses."""
    if value is None:return ''
    try:
        import pandas as pd
        if pd.isna(value):return ''
    except (ImportError,TypeError,ValueError):pass
    from .ion_labels import LEGACY
    found=set()
    for raw in re.split(r'\s*;\s*|\s*,\s*',str(value)):
        raw=raw.strip()
        if not raw:continue
        match=re.search(r'\[([0-9]+(?:\.[0-9]+)?)\]',raw)
        mass=float(match.group(1)) if match else LEGACY.get(raw)
        approved=_approved(mass,family)
        if approved:found.add(approved[0])
    return '; '.join(format_ion(name,mz) for mz,name in APPROVED[family] if mz in found)

def count_selected_text(value):
    return sum(bool(token.strip()) for token in str(value).split(';') if token.strip())

def count_selected_fragments(fragments):
    return sum(count_selected_text(filter_fragments(fragments,f)) for f in APPROVED)

def count_matched_peaks(scan, ppm=20., min_relative_intensity=0.001, allowed_targets=None):
    """Count measured peaks matching the nine reported ions, including duplicates.

    Each measured peak counts once even if tolerance windows overlap.
    """
    import numpy as np
    min_relative_intensity=.001
    allowed=None if allowed_targets is None else frozenset(float(x) for x in allowed_targets)
    key=(float(ppm),float(min_relative_intensity),allowed)
    cache=getattr(scan,'_reported_peak_count_cache',{})
    if key in cache:return cache[key]
    maximum=float(np.max(scan.intensity)) if len(scan.intensity) else 0.
    mask=np.zeros(len(scan.mz),dtype=bool)
    if maximum>0:
        for family in APPROVED.values():
            for target,_ in family:
                if allowed is not None and target not in allowed:continue
                mask |= np.abs(scan.mz-target)<=target*float(ppm)*1e-6
        mask &= np.isfinite(scan.intensity)&(scan.intensity>maximum*min_relative_intensity)
    count=int(mask.sum())
    cache[key]=count;scan._reported_peak_count_cache=cache
    return count
