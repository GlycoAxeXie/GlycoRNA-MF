"""Glyco-nucleoside-only boundary policy; no identity or ion-selection rules."""
from contextvars import ContextVar
import numpy as np
from scipy.signal import find_peaks
active = ContextVar('glyconuc_ms1_boundary_policy', default=False)

def bounds(y, p, threshold):
    """Follow the peak to its 4% floor or a resolved, low inter-peak valley.

    Small ripples above half height cannot terminate a main peak. Below half
    height, a neighboring maximum must have prominence at least the existing
    boundary floor and three robust noise sigma before its intervening valley can partition the signal.
    No RT window, analyte identity or target Volume is used.
    """
    floor = float(y[p])*threshold
    left = right = int(p)
    while left > 0 and y[left] > floor: left -= 1
    while right < len(y)-1 and y[right] > floor: right += 1
    # Estimate point noise in the low half of the measured envelope. The
    # factor 1.4826 converts MAD to sigma; sqrt(2) accounts for differences.
    delta=np.diff(y)
    low=(y[:-1] < .5*y[p]) & (y[1:] < .5*y[p])
    sample=delta[low] if np.count_nonzero(low)>=3 else delta
    noise=1.4826*np.median(np.abs(sample-np.median(sample)))/np.sqrt(2.) if len(sample) else 0.
    peaks, _ = find_peaks(y, prominence=max(floor,3.*noise))
    for other in peaks[peaks < p][::-1]:
        valley = int(other) + int(np.argmin(y[other:p+1]))
        if left < valley < p and y[valley] <= .5*y[p]:
            left = valley
            break
    for other in peaks[peaks > p]:
        valley = int(p) + int(np.argmin(y[p:other+1]))
        if p < valley < right and y[valley] <= .5*y[p]:
            right = valley
            break
    return left, right
