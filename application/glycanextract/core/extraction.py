"""One extraction rule shared by detection, quantitation and display.
centroid_sum sums ALL centroid intensities in an inclusive +/- ppm window.
This function does not centroid profile spectra or integrate across m/z.
"""
from functools import lru_cache
import numpy as np
MODES=('centroid_sum','strongest')

def validate_mode(mode):
    if mode not in MODES:
        raise ValueError(f'Unknown extraction mode {mode!r}; choose {MODES}')
    return mode

@lru_cache(maxsize=8192, typed=True)
def _window_bounds(target, ppm):
    if not np.isfinite(target) or target <= 0 or not np.isfinite(ppm) or ppm <= 0:
        raise ValueError('Target m/z and ppm must be positive finite values')
    tol = target * ppm * 1e-6
    return np.nextafter(target - tol, -np.inf), np.nextafter(target + tol, np.inf)

def extract_window(mz,intensity,target,ppm=10.0,mode='centroid_sum'):
    validate_mode(mode)
    lower, upper = _window_bounds(target, ppm)
    masses = np.asarray(mz)
    lo = masses.searchsorted(lower, 'left')
    hi = masses.searchsorted(upper, 'right')
    if hi<=lo:return 0.0,float('nan')
    seg=np.asarray(intensity[lo:hi],float)
    if mode=='strongest':
        j=int(np.argmax(seg));return float(seg[j]),float(mz[lo+j])
    total=float(np.sum(seg))
    observed=float(np.dot(mz[lo:hi],seg)/total) if total>0 else float('nan')
    return total,observed

def extract_intensities(mz, intensity, targets, ppm=10.0, mode='centroid_sum'):
    """Batch the identical inclusive windows without prefix-sum cancellation."""
    validate_mode(mode)
    targets=np.asarray(targets,float)
    if np.any(~np.isfinite(targets)) or np.any(targets<=0) or not np.isfinite(ppm) or ppm<=0:
        raise ValueError('Target m/z and ppm must be positive finite values')
    tol=targets*ppm*1e-6
    lo=np.searchsorted(mz,np.nextafter(targets-tol,-np.inf),'left')
    hi=np.searchsorted(mz,np.nextafter(targets+tol,np.inf),'right')
    if mode=='centroid_sum':
        return np.array([np.sum(intensity[a:b],dtype=float) for a,b in zip(lo,hi)])
    return np.array([np.max(intensity[a:b],initial=0.) for a,b in zip(lo,hi)],float)

def extract_tracked_intensities(mz,intensity,targets,spacing_mz=.0025,spacing_ppm=7.,uncertainty=.5,min_intensity=100.,max_ppm=50.,return_mz=False):
    """Nearest centroid with signal-dependent precision; never interpolates ions.

    The isotope spacing tolerance and the XIC centroid uncertainty are distinct.
    Weak centroids can drift more than a high-abundance mean ion mass.
    """
    xs=np.asarray(targets,float)
    if len(mz)==0:return (np.zeros(len(xs)),np.full(len(xs),np.nan)) if return_mz else np.zeros(len(xs))
    if np.any(xs<=0) or np.any(~np.isfinite(xs)):raise ValueError('Invalid target masses')
    k=np.searchsorted(mz,xs);left=np.clip(k-1,0,len(mz)-1);right=np.clip(k,0,len(mz)-1)
    k=np.where(abs(mz[left]-xs)<abs(mz[right]-xs),left,right)
    it=np.asarray(intensity[k],float)
    tol=np.minimum(spacing_mz+xs*spacing_ppm*1e-6+uncertainty/np.sqrt(np.maximum(it,1.)),xs*max_ppm*1e-6)
    ok=(abs(mz[k]-xs)<=tol)&(it>=min_intensity)
    values=np.where(ok,it,0.)
    return (values,np.where(ok,mz[k],np.nan)) if return_mz else values
