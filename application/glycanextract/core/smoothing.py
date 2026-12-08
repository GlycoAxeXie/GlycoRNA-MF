import numpy as np
from scipy.signal import savgol_filter

def smooth_xic(y, window=7, polyorder=2):
    y = np.asarray(y, dtype=float)
    if len(y) < 5: return y
    w = min(window, len(y) if len(y)%2 else len(y)-1)
    w = max(5, w)
    if w > len(y): return y
    return savgol_filter(y, w, min(polyorder, w-2), mode='interp')
