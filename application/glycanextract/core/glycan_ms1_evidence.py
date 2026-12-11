"""Measured Glycan admission and coverage-aware isotope scoring.

Use the same theoretical C13 channels, ppm windows and centroid sums as MS1
extraction. Minimum support is sample independent; no score or comparator is
used to choose admission. RNA and Glyco-nucleoside retain their existing path.
"""
import math
import numpy as np
from scipy.ndimage import gaussian_filter1d
from .extraction import extract_window

C13 = 1.00335483507
MIN_JOINT_SCANS = 3
MIN_CONSECUTIVE_SCANS = 2
MEASURED_PEAK_SUPPORT = "coherent_peak_measured_isotopes"
WEAK_PEAK_SUPPORT = "coherent_peak_weak_isotope_envelope"
BRIDGED_PEAK_SUPPORT = "coherent_peak_bridged_isotopes"
PEAK_SUPPORT_REASONS = (MEASURED_PEAK_SUPPORT, WEAK_PEAK_SUPPORT, BRIDGED_PEAK_SUPPORT)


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


def coherent_peak_support(rt, m, i1, i2, minus, om, o1, o2, theory,
                          target, spacing, left, right, cycle,
                          tolerance_mz, tolerance_ppm, has_alternative_charge):
    """Evaluate measured isotope evidence over a single chromatographic lobe."""
    if right - left < 2 or cycle <= 0:
        return None
    limit = max(float(tolerance_mz), target * float(tolerance_ppm) * 1e-6)
    window = slice(left, right + 1)
    time = rt[window]
    mono, first, second = m[window], i1[window], i2[window]
    joint = (mono > 0) & (first > 0) & (abs(o1[window] - om[window] - spacing) <= limit)
    adjacent = np.diff(time) <= 1.5 * cycle
    apex = int(np.argmax(mono))
    supported = np.flatnonzero(joint)
    if supported.size < 2:
        return None

    # A single missing observation can connect neighboring isotope evidence.
    # Both endpoint observations must corroborate the same lobe.
    triplet = (second[:-2] > 0).astype(int) + (second[1:-1] > 0) + (second[2:] > 0)
    missing_one = (joint[:-2] & ~joint[1:-1] & joint[2:]
                   & adjacent[:-1] & adjacent[1:]
                   & ((mono[1:-1] == 0) | (first[1:-1] == 0)))
    bridging = missing_one & (triplet >= 2)
    values = np.vstack((mono, first))
    endpoints = np.maximum(values[:, :-2], values[:, 2:])
    minimum = np.minimum(values[:, :-2], values[:, 2:])
    bridging &= np.all(minimum >= .25 * endpoints, axis=0)
    bridging &= np.all((values[:, 1:-1] == 0) |
                       ((values[:, 1:-1] >= .5 * minimum)
                        & (values[:, 1:-1] <= 2.5 * endpoints)), axis=0)
    ratios = np.divide(values[:, 2:], values[:, :-2],
                       out=np.zeros_like(endpoints), where=values[:, :-2] > 0)
    bridging &= (ratios[0] >= .4 * ratios[1]) & (ratios[0] <= 2.5 * ratios[1])
    # A shared measured M/M+1/M+2 envelope on both sides of one
    # missed cycle supports continuity even when scan-level ratios fluctuate.
    second_spacing = (second > 0) & (abs(o2[window] - om[window] - 2. * spacing) <= limit)
    measured_bridge = (missing_one & second_spacing[:-2] & second_spacing[2:]
                       & (mono[1:-1] == 0) & (first[1:-1] == 0) & ~bridging)
    bridging |= measured_bridge
    steps = np.diff(supported)
    linked = (steps == 1) & adjacent[supported[:-1]]
    skips = np.flatnonzero(steps == 2)
    linked[skips] = bridging[supported[skips]]
    segments = np.split(supported, np.flatnonzero(~linked) + 1)
    for segment in segments:
        if len(segment) < 2 or not segment[0] - 1 <= apex <= segment[-1] + 1:
            continue
        if segment[-1] - segment[0] + 1 > len(segment) + 1:
            continue
        lo = max(0, int(segment[0]) - 1)
        hi = min(len(time), int(segment[-1]) + 2)
        shape = values[:, lo:hi].copy()
        holes = segment[:-1][np.diff(segment) == 2] + 1 - lo
        shape[:, holes] = np.where(shape[:, holes] > 0, shape[:, holes],
                                   (shape[:, holes - 1] + shape[:, holes + 1]) / 2)
        shape = gaussian_filter1d(shape, .8, axis=1, mode='constant')
        coelution = np.dot(*shape) / np.prod(np.linalg.norm(shape, axis=1))
        if coelution < .85 or abs(int(np.argmax(shape[0])) - int(np.argmax(shape[1]))) > 2:
            continue
        region = slice(lo, hi)
        if not np.all(adjacent[lo:hi - 1]):
            continue
        # Background is estimated independently per isotope from nearby flanks.
        flank = max(2, int(round(.15 / cycle)))
        before, after = left + lo, left + hi
        outside = np.r_[max(0, before - flank):before, after:min(len(rt), after + flank)]
        background = np.vstack((m[outside], i1[outside], minus[outside]))
        median = np.median(background, axis=1) if outside.size else np.zeros(3)
        noise = (np.maximum(1., 1.4826 * np.median(abs(background - median[:, None]), axis=1))
                 if outside.size else np.ones(3))
        floor = median + 3. * noise
        above = segment[(mono[segment] > floor[0]) & (first[segment] > floor[1])]
        if len(above) < 2:
            continue
        if np.count_nonzero(minus[left + above] > max(.01 * mono[apex], floor[2])) >= 2:
            continue

        area = np.trapezoid([mono[region], first[region], second[region]], time[region], axis=1)
        observed = area / area[0]
        expected = np.asarray(theory[:3])
        ratio = observed[1] / max(expected[1], .02)
        similarity = np.dot(observed, expected) / (np.linalg.norm(observed) * np.linalg.norm(expected))
        if ratio > 2.8 or observed[2] > 3.5 * expected[2]:
            continue
        if has_alternative_charge(left + above, mono[above]):
            continue

        # Weak M+1 envelopes need additional measured evidence. Keep the
        # envelope discrepancy available for review through the admission reason.
        if holes.size and np.any(measured_bridge[lo + holes - 1]):
            if .35 <= ratio and similarity >= .90:
                return BRIDGED_PEAK_SUPPORT, len(above)
            continue
        if ratio < .35 or similarity < .90:
            if len(above) < 4 or np.count_nonzero(second_spacing[above]) < 2:
                continue
            return WEAK_PEAK_SUPPORT, len(above)
        return MEASURED_PEAK_SUPPORT, len(above)
    return None


def conflicting_bridged_features(candidates, evidence):
    """Keep an existing feature's ions when a gap-bridged candidate shares them."""
    import json

    keys = [f'{c.code}|z{c.charge}|{c.rt:.9f}' for c in candidates]
    bridged = {key for key, candidate in zip(keys, candidates)
               if candidate.ms1_admission_reason == BRIDGED_PEAK_SUPPORT}
    if not bridged:
        return set()
    established = set(keys) - bridged
    conflicts = set()
    for key, measured in zip(keys, evidence):
        parents = {plan.get('parent_feature_key')
                   for plan in json.loads(measured['near_mass_exclude_ions'])}
        if measured['near_mass_excluded']:
            parents.add(measured['near_mass_parent'])
        if key in bridged and parents & established:
            conflicts.add(key)
        elif key in established:
            conflicts.update(parents & bridged)
    return {i for i, key in enumerate(keys) if key in conflicts}
