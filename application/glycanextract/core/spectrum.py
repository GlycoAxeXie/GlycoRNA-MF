"""MS1 spectrum linkage utilities for GlycanExtract."""
import numpy as np
from .mzml import iter_ms1

def nearest_feature_spectra(mzml_path, features, half_width=3.0):
    """Return local MS1 windows from the scan nearest each feature RT, in one mzML pass."""
    targets=np.asarray([float(f['rt']) for f in features], dtype=float)
    centers=np.asarray([float(f['observed_mz']) for f in features], dtype=float)
    best_dt=np.full(len(targets), np.inf); out=[None]*len(targets)
    if not len(targets): return out
    for rt,mz,inten in iter_ms1(mzml_path):
        # only features plausibly near this scan need updating
        cand=np.where(np.abs(targets-rt) < best_dt)[0]
        for i in cand:
            dt=abs(targets[i]-rt)
            if dt < best_dt[i]:
                lo,hi=centers[i]-half_width,centers[i]+half_width
                a=np.searchsorted(mz,lo); b=np.searchsorted(mz,hi,'right')
                best_dt[i]=dt; out[i]=(float(rt), mz[a:b].copy(), inten[a:b].copy())
    return out
