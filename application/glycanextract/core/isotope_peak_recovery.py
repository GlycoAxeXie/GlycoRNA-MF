"""Supplement native glycan peaks using measured isotope evidence only."""
import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.signal import find_peaks


def recover(raw, isotope1, isotope2, observed, observed1, observed2,
            rt, native, theory, target, charge, ppm, spacing_mz, spacing_ppm,
            min_height=0., relative_height_pct=0.):
    traces = [gaussian_filter1d(np.asarray(v, float), 1.)
              for v in (raw, isotope1, isotope2)]
    shape = traces[0]
    floor = max(float(min_height), float(shape.max(initial=0)) *
                max(0., float(relative_height_pct)) / 100.)
    peaks, _ = find_peaks(shape)
    retained = set(map(int, native))
    for p in peaks:
        if p in retained or shape[p] < floor:
            continue
        # Require measured support on both sides, not an interpolated shoulder.
        lo, hi = max(0, p-3), min(len(shape), p+4)
        if p-lo < 2 or hi-p-1 < 2:
            continue
        window = slice(lo, hi)
        joint = np.logical_and.reduce([
            np.asarray(v)[window] > max(100., shape[p]*.02)
            for v in (raw, isotope1, isotope2)])
        # A five-scan lobe can be resolved when the scan grid straddles its
        # edges. Require at least four consecutive three-isotope scans and
        # stronger co-elution, envelope and centroid evidence in that case.
        joint_count = int(joint.sum())
        # Five aligned scans form an eligible evidence tier only when four
        # consecutive scans have all three raw isotopes. Fewer scans cannot
        # establish the measured lobe on this acquisition grid.
        if joint_count < 5:
            continue
        sparse = joint_count == 5 and np.any(np.convolve(joint.astype(int), np.ones(4, int), mode='valid') == 4)
        if joint_count == 5 and not sparse:
            continue
        u = traces[0][window]
        if np.std(u) == 0:
            continue
        correlations = [np.corrcoef(u, v[window])[0, 1]
                        if np.std(v[window]) > 0 else 0.
                        for v in traces[1:]]
        if correlations[0] < .84 or correlations[1] < .78:
            continue
        if sparse and (correlations[0] < .90 or correlations[1] < .85):
            continue
        # A stronger neighboring lobe is not the isotope apex of this lobe.
        if any(not np.any(np.abs(find_peaks(v)[0]-p) <= 1) for v in traces[1:]):
            continue
        ratios = np.asarray([v[p] for v in traces])/max(shape[p], 1.)
        expected = np.asarray(theory[:3], float)
        ratio_error = np.mean(abs(np.log((ratios[1:]+.02)/(expected[1:]+.02))))
        if np.exp(-1.35*ratio_error) < .60:
            continue
        if sparse and np.exp(-1.35*ratio_error) < .70:
            continue
        r1, r2 = ratios[1:]/np.maximum(expected[1:], .02)
        cosine = np.dot(ratios, expected)/(np.linalg.norm(ratios)*np.linalg.norm(expected))
        if not (.35 <= r1 <= 2.8 and .25 <= r2 <= 3.5 and cosine >= .90):
            continue
        if sparse and cosine < .95:
            continue
        # All three centroids must support the configured isotope spacing and mass.
        obs = [np.asarray(v)[window] for v in (observed, observed1, observed2)]
        valid = joint & np.logical_and.reduce([np.isfinite(v) for v in obs])
        tolerance = max(float(spacing_mz), target*float(spacing_ppm)*1e-6)
        for k in (1, 2):
            valid &= abs(obs[k]-obs[0]-k*1.00335483507/charge) <= tolerance
        valid &= abs(obs[0]/target-1)*1e6 <= float(ppm)
        if valid.sum() < (5 if sparse else 6):
            continue
        retained.add(int(p))
    return np.asarray(sorted(retained), dtype=int)
