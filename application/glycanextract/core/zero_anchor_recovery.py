"""Recover a zero result caused by switching to an absent monoisotopic anchor.

No reference table is consulted; native positive integrations are unchanged.
"""
import numpy as np
from scipy.ndimage import gaussian_filter1d

EVENTS = []


def recover(f, t, A, targets, result, native, anchor_ratio=1.5, ignore_m2=False):
    if f.get('glycan_quant_role') != 'representative' or result['volume'] != 0:
        return result
    original = int(f['charge'])
    anchor = int(result.get('integration_anchor_charge', original))
    if anchor == original:
        return result
    t, A, targets = np.asarray(t), np.asarray(A), np.asarray(targets)
    c = int(np.argmin(abs(t-f['rt'])))
    near = slice(max(0, c-1), min(len(t), c+2))
    alternative_mono = (targets[:, 1] == anchor) & (targets[:, 2] == 0)
    if A[near][:, alternative_mono].max(initial=0) > 0:
        return result
    js = [np.flatnonzero((targets[:, 1] == original) &
                        (targets[:, 2] == k)) for k in range(2 if ignore_m2 else 3)]
    if any(len(j) != 1 for j in js):
        return result
    raw = A[:, [int(j[0]) for j in js]]
    window = slice(max(0, c-3), min(len(t), c+4))
    joint = np.flatnonzero(np.all(raw[window] > 0, axis=1))
    if len(joint) < 2 or not np.any(np.diff(joint) == 1):
        return result
    if (float(f.get('centroid_spacing_quality', 0)) < .65 or
        float(f.get('isotope_corr_m1', 0)) < .8 or
        (not ignore_m2 and float(f.get('isotope_corr_m2', 0)) < .8)):
        return result
    smooth = gaussian_filter1d(raw, .65, axis=0)
    mono = smooth[window, 0]
    if np.std(mono) == 0:
        return result
    correlations = [float(np.corrcoef(mono, smooth[window, k])[0, 1])
                    if np.std(smooth[window, k]) > 0 else 0.
                    for k in ((1,) if ignore_m2 else (1, 2))]
    from .pipeline import _theoretical_envelope
    theory = _theoretical_envelope(f['library_name'], 1 if ignore_m2 else 2)
    envelope = smooth[near].max(axis=0)
    observed = envelope/max(envelope[0], 1.)
    ratio = observed[1:]/np.maximum(theory[1:], .02)
    cosine = float(np.dot(observed, theory)/max(
        np.linalg.norm(observed)*np.linalg.norm(theory), 1e-20))
    if not (.35 <= ratio[0] <= 2.8 and (ignore_m2 or .25 <= ratio[1] <= 3.5) and cosine >= .90):
        return result
    # Retry the identical integrator with the measured original M anchor fixed.
    # Integration, background, channel selection and boundary functions are native.
    recovered = native(f, t, A, targets, anchor_ratio=float('inf'))
    if recovered['volume'] <= 0:
        return result
    EVENTS.append(dict(code=str(f['code']), rt=float(f['rt']),
                       original_charge=original, absent_anchor_charge=anchor,
                       correlations=correlations, joint_measured_scans=int(len(joint)),
                       isotope_cosine=cosine,
                       recovered_volume=float(recovered['volume'])))
    return recovered
