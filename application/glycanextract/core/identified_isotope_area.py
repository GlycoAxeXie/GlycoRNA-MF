"""Area profiles for the integrator's already accepted isotope channels."""
import json
import numpy as np


def profiles(state, rt, result, representative_charge, ownership_traces=None):
    """Return raw, ownership-adjusted channel traces; do not reselect ions."""
    selected = json.loads(result.get('quant_ion_details', '[]') or '[]')
    # Quantitation may mask channels claimed by a competing feature. Peak
    # Area must use that same ownership-adjusted signal, not the raw pool.
    traces = (np.asarray(ownership_traces, dtype=float).T if ownership_traces is not None
              else np.asarray(state['vys'], dtype=float))
    targets = state['volume_targets']
    if not selected or traces.size == 0:
        return (np.asarray(rt, float), [])
    out = []
    for ion in selected:
        if int(ion['charge']) != int(representative_charge):
            continue
        # Peak Area uses only the monoisotopic M channel (isotope index 0).
        # Higher isotopes remain available to the independent Volume,
        # isotope-identification and scoring paths, but are not added to Area.
        if int(ion['isotope']) != 0:
            continue
        for j, (z, isotope, mass) in enumerate(targets):
            if int(z) == int(ion['charge']) and int(isotope) == 0:
                out.append((traces[j], float(ion['rt_start']), float(ion['rt_end'])))
                break
    return (np.asarray(rt, float), out)
