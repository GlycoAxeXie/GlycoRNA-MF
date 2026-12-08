"""One MS1 chromatographic lobe per glycan/charge in DIA mode.

Inspired by GlycanDIAFinder's Gaussian sigma=1 and apex/baseline >=2.
No fixed RT exclusion: resolved close isomers can survive. Quantification
always uses the existing raw-intensity integrators, never this shape trace.
"""
import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.signal import find_peaks, peak_prominences


def _sustained(deltas, epsilon):
    active = np.asarray(deltas)[np.abs(deltas) > epsilon] > epsilon
    return bool(len(active) >= 2 and np.any(active[:-1] & active[1:]))


def detect_dia_lobes(raw, min_height=0.0, relative_height_pct=0.0):
    raw = np.asarray(raw, dtype=float)
    if raw.ndim != 1 or not np.isfinite(raw).all() or np.any(raw < 0):
        raise ValueError('DIA chromatogram must be finite, nonnegative and one-dimensional')
    shape = gaussian_filter1d(raw, 1.0, mode='nearest') if len(raw) else raw.copy()
    if len(raw) < 5 or not np.any(raw > 0):
        return np.empty(0, dtype=int), shape
    floor = max(float(min_height), float(shape.max()) * max(0., float(relative_height_pct)) / 100.)
    peaks, _ = find_peaks(shape, height=floor, plateau_size=(1, None))
    if not len(peaks):
        return peaks, shape
    _, left, right = peak_prominences(shape, peaks)
    accepted = []
    for p, a, b in zip(peaks, left, right):
        baseline = max(shape[a], shape[b])
        # Both flanks must have sustained support, allowing flat-top samples.
        eps = max(shape[p] * 1e-8, np.finfo(float).eps)
        rising = _sustained(np.diff(shape[a:p + 1]), eps)
        falling = _sustained(-np.diff(shape[p:b + 1]), eps)
        measured = np.count_nonzero(raw[a:b + 1] >= max(shape[p] * .1, eps))
        if shape[p] >= 2. * baseline and rising and falling and measured >= 3:
            accepted.append(int(p))
    # Equal-height maxima can share outer prominence bases. Check the actual
    # intervening valley too; shallow dips are a single unresolved lobe.
    i = 0
    while i + 1 < len(accepted):
        p, q = accepted[i:i + 2]
        valley = float(np.min(shape[p:q + 1]))
        if valley > .5 * min(shape[p], shape[q]):
            del accepted[i if shape[p] < shape[q] else i + 1]
            i = max(0, i - 1)
        else:
            i += 1
    return np.asarray(accepted, dtype=int), shape


def detect_gd_peaks(raw, rt, min_height=0., relative_height_pct=0.):
    """GD find_filter_peaks/check_peaks_distance numerical rules (sigma=1).

    Keep original neighboring-pair elimination, including ties favoring the
    later peak. GD supplies prominence bases, not integration boundaries.
    """
    raw=np.asarray(raw,dtype=float);rt=np.asarray(rt,dtype=float)
    if raw.shape!=rt.shape or raw.ndim!=1 or not np.isfinite(raw).all() or np.any(raw<0):
        raise ValueError('Invalid chromatogram')
    shape=gaussian_filter1d(raw,1.) if len(raw) else raw.copy()
    peaks,_=find_peaks(shape)
    if not len(peaks):return peaks,shape
    _,left,right=peak_prominences(shape,peaks)
    floor=max(float(min_height),float(shape.max())*max(0.,relative_height_pct)/100.)
    accepted=[int(p) for p,a,b in zip(peaks,left,right)
              if shape[p]>=2*max(shape[a],shape[b]) and shape[p]>=floor]
    retained=set(accepted)
    for p,q in zip(accepted,accepted[1:]):
        if abs(rt[q]-rt[p])<.2:
            retained.discard(p if shape[q]>=shape[p] else q)
    return np.asarray(sorted(retained),dtype=int),shape


def policy_for_method(method):
    # Both RNA and glycan share MS1 detection, independent of MS2 acquisition.
    return 'glycandia'
