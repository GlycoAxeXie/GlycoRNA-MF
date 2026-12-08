"""RNA-only post-identification boundaries; never changes admission or scores."""
import numpy as np
from scipy.ndimage import gaussian_filter1d
from scipy.signal import find_peaks


def peak_bounds(times, signal, apex):
    """Ignore small rebounds; stop at sustained background or a resolved valley."""
    t=np.asarray(times,float);raw=np.maximum(np.asarray(signal,float),0.)
    if len(t)<3 or not np.any(raw>0):return None
    smooth=gaussian_filter1d(raw,1.)
    anchor=int(np.argmin(abs(t-float(apex))))
    lo=max(0,anchor-2);hi=min(len(t),anchor+3)
    p=lo+int(np.argmax(smooth[lo:hi]));height=float(smooth[p])
    floor=float(np.quantile(raw,.05))
    low=raw[raw<=np.quantile(raw,.2)]
    noise=max(1.,1.4826*float(np.median(abs(low-np.median(low)))))
    threshold=max(floor+3.*noise,.02*height)
    peaks,_=find_peaks(smooth,prominence=max(.1*height,3.*noise),distance=3)
    left_limit=0;right_limit=len(t)-1
    for direction in (-1,1):
        other=peaks[peaks<p][::-1] if direction<0 else peaks[peaks>p]
        for q in other:
            a,b=sorted((p,int(q)));v=a+int(np.argmin(smooth[a:b+1]))
            if a<v<b and smooth[v]<=.75*min(height,float(smooth[q])):
                if direction<0:left_limit=v
                else:right_limit=v
                break
    ends=[]
    for step,limit in [(-1,left_limit),(1,right_limit)]:
        index=p;below=0;first=p
        while index!=limit:
            index+=step
            if smooth[index]<=threshold:
                if below==0:first=index
                below+=1
                if below>=3:index=first;break
            else:below=0
        ends.append(index)
    left,right=ends
    if right<=left:return None
    return dict(start=float(t[left]),end=float(t[right]),apex=float(t[p]),
                left=left,right=right,baseline=floor,noise=noise,threshold=threshold)


def integrate_signal(times, signal, apex):
    """Keep native background subtraction and integrate measured knots in seconds."""
    bounds=peak_bounds(times,signal,apex)
    if bounds is None:return None
    t=np.asarray(times,float);raw=np.maximum(np.asarray(signal,float),0.)
    y=np.maximum(raw-.45*np.quantile(raw,.05),0.)
    l,r=bounds['left'],bounds['right']
    return bounds,float(np.trapezoid(y[l:r+1],t[l:r+1]*60.))


def prepare_ms1(mzml,rows,method):
    from .mzml import iter_ms1
    from .extraction import extract_window
    # Read source once and cache identical precursor traces. Scope and ppm
    # are the actual GUI method; no widening of the mass extraction window.
    ppm=float(method.get('ms1_mass_error_ppm',method.get('ppm',10)))
    targets=sorted({float(row['observed_mz']) for row in rows})
    traces={target:[] for target in targets};times=[]
    for rt,mz,intensity in iter_ms1(mzml):
        if not method.get('full_rt',True) and not float(method.get('rt_min',0))<=rt<=float(method.get('rt_max',60)):continue
        if not method.get('full_mz',True):
            mask=(mz>=float(method.get('mz_min',0)))&(mz<=float(method.get('mz_max',3000)));mz=mz[mask];intensity=intensity[mask]
        times.append(rt)
        for target in targets:traces[target].append(extract_window(mz,intensity,target,ppm,'centroid_sum')[0])
    out=[]
    for row in rows:
        record=dict(row);result=integrate_signal(times,traces[float(row['observed_mz'])],float(row['rt']))
        if result is not None:
            b,area=result
            # RNA-DDA keeps its existing monoisotopic endpoint-background
            # area formula; only its integration endpoints are repaired.
            raw=np.asarray(traces[float(row['observed_mz'])],float)
            l,r=b['left'],b['right'];edge=min(raw[l],raw[r])
            baseline=edge if edge<.8*max(float(raw[l:r+1].max()),1.) else 0.
            area=float(np.trapezoid(np.maximum(raw[l:r+1]-baseline,0.),np.asarray(times)[l:r+1]*60.))
            record.update(rna_display_rt_start=b['start'],rna_display_rt_end=b['end'],
                rna_display_apex_rt=b['apex'],rna_ms1_peak_area=area,rna_boundary_version=1)
        out.append(record)
    return out
