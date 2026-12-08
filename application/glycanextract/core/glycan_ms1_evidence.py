"""Measured Glycan admission and coverage-aware isotope scoring.

Use the same theoretical C13 channels, ppm windows and centroid sums as MS1
extraction. Minimum support is sample independent; no score or comparator is
used to choose admission. RNA and Glyco-nucleoside retain their existing path.
"""
import math
import numpy as np
from .extraction import extract_window

C13 = 1.00335483507
MIN_JOINT_SCANS = 3
MIN_CONSECUTIVE_SCANS = 2


def admission(m, i1, om, o1, target, spacing, ppm, left, right, apex,
              tolerance_mz, tolerance_ppm):
    ids = np.arange(int(left), int(right) + 1)
    joint = ((m[ids] > 0) & (i1[ids] > 0)
             & np.isfinite(om[ids]) & np.isfinite(o1[ids]))
    joint &= np.abs(om[ids] - target) <= np.nextafter(target * ppm * 1e-6, np.inf)
    t1 = target + spacing
    joint &= np.abs(o1[ids] - t1) <= np.nextafter(t1 * ppm * 1e-6, np.inf)
    limit = max(float(tolerance_mz), target * float(tolerance_ppm) * 1e-6)
    joint &= np.abs(o1[ids] - om[ids] - spacing) <= limit
    count = int(joint.sum())
    longest = current = 0
    for present in joint:
        current = current + 1 if present else 0
        longest = max(longest, current)
    if count < MIN_JOINT_SCANS:
        return False, 'insufficient_measured_M_M1_scans', count, longest
    if longest < MIN_CONSECUTIVE_SCANS:
        return False, 'no_consecutive_measured_M_M1', count, longest
    if not np.any(joint & (np.abs(ids - int(apex)) <= 1)):
        return False, 'no_measured_M_M1_near_apex', count, longest
    return True, 'measured_M_M1_supported', count, longest


def scan_score(mz, intensity, target, charge, theory, ppm,
               tolerance_mz, tolerance_ppm):
    mono, observed = extract_window(mz, intensity, target, ppm, 'centroid_sum')
    if mono <= 0:
        return 0., False, 0, mono
    spacing = C13 / abs(int(charge))
    limit = max(float(tolerance_mz), target * float(tolerance_ppm) * 1e-6)
    present = []
    ratios = []
    for k in range(1, min(4, len(theory) - 1) + 1):
        value, mass = extract_window(mz, intensity, target + k * spacing,
                                     ppm, 'centroid_sum')
        if value <= 0 or not np.isfinite(mass) or abs(mass - observed - k * spacing) > limit:
            break
        expected = max(0., float(theory[k]))
        actual = value / mono
        similarity = min(expected, actual) / max(expected, actual) if max(expected, actual) > 0 else 0.
        ratios.append(1. / (1. + math.exp(-10. * (similarity - .5))))
        present.append(k)
    if not present:
        return 0., False, 0, mono
    # Distribution mismatch is scored; weak real M+1 has no ratio hard gate.
    weights = np.exp(-1.25 * np.asarray(present))
    score = float(np.average(ratios, weights=weights))
    if len(present) == 1:
        score *= .8
    return score, True, len(present), mono


def peak_score(scans, target, charge, theory, left, right, ppm,
               tolerance_mz, tolerance_ppm):
    scores = []
    mono_weights = []
    valid = []
    for idx in range(int(left), int(right) + 1):
        _, mz, intensity = scans[idx]
        score, supported, _, mono = scan_score(
            mz, intensity, target, charge, theory, ppm,
            tolerance_mz, tolerance_ppm)
        scores.append(score)
        mono_weights.append(max(0., mono))
        valid.append(supported)
    count = int(sum(valid))
    denominator = float(sum(mono_weights))
    if not denominator:
        return 0., count, len(scores), 0.
    # All measured M scans stay in the denominator, including unsupported ones.
    # No Gaussian is fitted to isotope-valid scans; single scans cannot dominate
    # by making their own narrow fitted weighting kernel.
    weighted = float(np.dot(scores, mono_weights) / denominator)
    support = min(1., count / MIN_JOINT_SCANS)
    coverage = float(np.dot(valid, mono_weights) / denominator)
    return float(np.clip(weighted * support, 0., 1.)), count, len(scores), coverage
