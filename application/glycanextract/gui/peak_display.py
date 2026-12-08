"""Display-only peak closure. Never imported by the quantitation engine."""
import numpy as np

def smoothed_glycan_trace(x,y,start,end,row,points=7,apex=None):
    """Smooth only bounded display samples; never write back to raw signals.

    Keep the original baseline correction and exact display endpoints. SG uses
    measured knots, before interpolation; artificial vertical closures are not
    counted as extra scans. Short peaks use the largest available odd window.
    """
    if row.get('_final_baseline'):
        x,y=baseline_corrected_peak_trace(x,y,start,end,row['_final_baseline'])
    else:
        x,y=isolated_peak_trace(x,y,start,end,None if row.get('_final_boundary',False) else apex)
    x=np.asarray(x,float);y=np.asarray(y,float).copy()
    left=1 if len(x)>1 and x[0]==x[1] else 0
    right=len(x)-1 if len(x)>1 and x[-1]==x[-2] else len(x)
    n=right-left;window=min(int(points),n if n%2 else n-1)
    if window%2==0:window-=1
    if window>=5:
        from scipy.signal import savgol_filter
        endpoints=y[[left,right-1]].copy()
        y[left:right]=np.maximum(savgol_filter(y[left:right],window,2,mode='interp'),0.)
        y[[left,right-1]]=endpoints
    elif window==3 and n>3:
        # A three-point quadratic fit is the identity, so use a light
        # triangular filter when only a short smoothing window is requested.
        local=y[left:right].copy()
        y[left+1:right-1]=(local[:-2]+2.*local[1:-1]+local[2:])/4.
    return continuous_trace(x,y)

def baseline_corrected_peak_trace(x,y,start,end,record):
    """Show the same endpoint-anchored final baseline used for raw integration."""
    x=np.asarray(x,float);y=np.asarray(y,float)
    knots=np.asarray(record['baseline_knots_rt'],float)
    factor=np.asarray(record['baseline_factor'],float)
    if len(knots)<2 or len(knots)!=len(factor):return isolated_peak_trace(x,y,start,end,None)
    if not (x[0]<=start<end<=x[-1]):return isolated_peak_trace(x,y,start,end,None)
    yy=y.copy()
    inside=(x>=start)&(x<=end)
    left=float(np.interp(start,x,y));right=float(np.interp(end,x,y))
    f=np.interp(x[inside],knots,factor)
    yy[inside]=np.maximum(yy[inside]-(right+(left-right)*f),0.)
    return isolated_peak_trace(x,yy,start,end,None)

def isolated_peak_trace(x,y,start,end,apex=None):
    x=np.asarray(x,float);y=np.asarray(y,float)
    if len(x)<2 or not np.isfinite(start) or not np.isfinite(end) or end<=start:
        return x.copy(),y.copy()
    left=max(float(start),float(x[0]));right=min(float(end),float(x[-1]))
    if apex is not None and len(y)>=3:
        from scipy.signal import find_peaks
        smooth=np.convolve(y,[.25,.5,.25],mode='same')
        peaks,_=find_peaks(smooth,prominence=max(float(smooth.max())*.03,1e-12))
        # A remote isotope/interference maximum must never move this feature's bounds.
        peaks=peaks[(x[peaks]>=left)&(x[peaks]<=right)]
        if len(peaks):
            p=int(peaks[np.argmin(abs(x[peaks]-float(apex)))])
            previous=peaks[peaks<p];following=peaks[peaks>p]
            if len(previous):
                a=int(previous[-1]);valley=a+int(np.argmin(smooth[a:p+1]));left=max(left,float(x[valley]))
            if len(following):
                b=int(following[0]);valley=p+int(np.argmin(smooth[p:b+1]));right=min(right,float(x[valley]))
    if right<=left:return np.array([]),np.array([])
    inside=(x>left)&(x<right)
    # Duplicate boundary x positions make explicit vertical closures to zero.
    # Boundary intensities are linearly interpolated for drawing, not integration.
    xx=np.r_[left,left,x[inside],right,right]
    yy=np.r_[0.,np.interp(left,x,y),y[inside],np.interp(right,x,y),0.]
    return xx,yy

def feature_bounds(row):
    def number(primary,fallback):
        v=row.get(primary,np.nan)
        if not np.isfinite(float(v)) or float(v)<=0:v=row.get(fallback,np.nan)
        return float(v)
    if row.get('instrument_mode')=='RNA':
        start=float(row.get('rna_display_rt_start',np.nan));end=float(row.get('rna_display_rt_end',np.nan))
        if np.isfinite(start+end) and 0<start<end:return start,end
    if row.get('_final_boundary',False):
        return float(row['peak_start_rt']),float(row['peak_end_rt'])
    return number('quant_rt_start','peak_start_rt'),number('quant_rt_end','peak_end_rt')

def continuous_trace(x,y):
    """Display-only shape-preserving cubic curve, retaining every measured knot."""
    x=np.asarray(x,float);y=np.asarray(y,float)
    if len(x)<3:return x.copy(),y.copy()
    a=1 if x[0]==x[1] else 0;b=len(x)-1 if x[-1]==x[-2] else len(x);xx=x[a:b];yy=y[a:b]
    if len(xx)<2 or np.any(np.diff(xx)<=0):return x.copy(),y.copy()
    h=np.diff(xx);m=np.diff(yy)/h;d=np.empty(len(xx))
    if len(xx)==2:d[:]=m[0]
    else:
        same=(m[:-1]!=0)&(m[1:]!=0)&(np.signbit(m[:-1])==np.signbit(m[1:]));d[1:-1]=0.
        w1=2*h[1:]+h[:-1];w2=h[1:]+2*h[:-1];d[1:-1][same]=(w1[same]+w2[same])/(w1[same]/m[:-1][same]+w2[same]/m[1:][same])
        for i,j,k in ((0,0,1),(-1,-1,-2)):
            edge=((2*h[j]+h[k])*m[j]-h[j]*m[k])/(h[j]+h[k])
            if np.sign(edge)!=np.sign(m[j]):edge=0.
            elif np.sign(m[j])!=np.sign(m[k]) and abs(edge)>3*abs(m[j]):edge=3*m[j]
            d[i]=edge
    sample=xx[:-1,None]+h[:,None]*(np.arange(6)/6.);delta=sample-xx[:-1,None]
    c0=(d[:-1]+d[1:]-2*m)/(h*h);c1=(3*m-2*d[:-1]-d[1:])/h
    values=(((c0[:,None]*delta+c1[:,None])*delta+d[:-1,None])*delta+yy[:-1,None]).ravel();values[::6]=yy[:-1]
    grid=np.r_[sample.ravel(),xx[-1]];values=np.r_[values,yy[-1]]
    if a:grid=np.r_[x[0],grid];values=np.r_[y[0],values]
    if b<len(x):grid=np.r_[grid,x[-1]];values=np.r_[values,y[-1]]
    return grid,np.clip(values,0,None)


def integrated_peak_trace(x,y,start,end):
    """Measured Glyco-nucleoside trace within actual bounds, no zero closure."""
    x=np.asarray(x,float);y=np.asarray(y,float)
    if len(x)<2 or not np.isfinite(start+end) or end<=start:return x.copy(),y.copy()
    left=max(float(start),float(x[0]));right=min(float(end),float(x[-1]))
    if right<=left:return np.array([]),np.array([])
    inside=(x>left)&(x<right)
    return np.r_[left,x[inside],right],np.r_[np.interp(left,x,y),y[inside],np.interp(right,x,y)]
