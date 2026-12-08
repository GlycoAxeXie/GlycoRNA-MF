"""Relative abundance from molecular-feature Volume within (glycan, charge).

For a given composition and charge state, every RT-resolved isomer contributes
its own Volume to that charge-specific denominator. Neither charge states
nor adjacent RT peaks are merged. Raw Peak Area and Volume remain unchanged.
"""
from collections import defaultdict
import math


def assign_isomer_relative_abundance(features, results, rt_tolerance=None):
    """Write Relative Abundance (%) for each row in a matching (code, charge) group.

    The rt_tolerance argument is retained only for backward call compatibility;
    RT isomers must NOT be grouped for this calculation.
    """
    if len(features) != len(results):
        raise ValueError('features and results length differ')
    totals = defaultdict(float)
    keys = []
    volumes = []
    for feature, result in zip(features, results):
        code = str(feature.get('code', feature.get('library_name', '')))
        charge = int(feature.get('charge', 1))
        key = (code, charge)
        volume = float(result.get('volume', 0.0) or 0.0)
        volume = max(0.0, volume) if math.isfinite(volume) else 0.0
        keys.append(key)
        volumes.append(volume)
        totals[key] += volume
    for result, key, volume in zip(results, keys, volumes):
        result['relative_abundance_pct'] = 100.0 * volume / totals[key] if totals[key] > 0 else 0.0
        result['isomer_volume_denominator'] = totals[key]
        result.pop('isomer_area_denominator', None)
        result['isomer_abundance_scope'] = 'same_glycan_same_charge_volume'
        # Delete stale v1.03 RT-charge-merged metadata when rerunning in memory.
        for field in ('isomer_group_volume', 'isomer_group_rt', 'isomer_group_charges'):
            result.pop(field, None)
    return results
