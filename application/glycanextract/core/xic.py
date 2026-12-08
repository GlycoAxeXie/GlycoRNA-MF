from __future__ import annotations
import numpy as np
from .mzml import iter_ms1
from .extraction import extract_window, extract_intensities, validate_mode

C13 = 1.00335483507

def _display_intensities(mz, intensity, targets, ppm, mode):
    """Same inclusive windows and individual sums; skip empty/singleton reductions."""
    targets=np.asarray(targets,float)
    tol=targets*ppm*1e-6
    lo=np.searchsorted(mz,np.nextafter(targets-tol,-np.inf),'left')
    hi=np.searchsorted(mz,np.nextafter(targets+tol,np.inf),'right')
    counts=hi-lo
    values=np.zeros(len(targets),float)
    single=np.flatnonzero(counts==1)
    values[single]=intensity[lo[single]] if mode=='centroid_sum' else np.maximum(intensity[lo[single]],0.)
    for j in np.flatnonzero(counts>1):
        a,b=int(lo[j]),int(hi[j])
        if mode=='centroid_sum':values[j]=np.sum(intensity[a:b],dtype=float)
        else:values[j]=np.max(intensity[a:b],initial=0.)
    return values


def _light_smooth(y):
    """One-scan triangular smoothing for display only.

    MS1 spacing in the supplied files is ~4-5 s.  The old 7-point SG filter
    spans roughly half a minute and can visibly broaden/narrow shoulders.
    This 3-point [1,2,1] filter preserves chromatographic peak geometry much
    better while removing single-scan centroid jitter.
    """
    y=np.asarray(y,float)
    if y.size < 3:
        return np.clip(y,0,None)
    z=y.copy()
    z[1:-1]=(y[:-2]+2.0*y[1:-1]+y[2:])/4.0
    return np.clip(z,0,None)


def _corr(a,b):
    a=np.asarray(a,float); b=np.asarray(b,float)
    ok=np.isfinite(a)&np.isfinite(b)
    if ok.sum()<4 or np.std(a[ok])==0 or np.std(b[ok])==0:
        return 0.0
    return float(np.corrcoef(a[ok],b[ok])[0,1])


def _feature_trace(channels):
    """Build an ECC-like MS1 feature trace without letting isotope interference
    change the peak shape.

    M is always retained. M+1..M+3 contribute only when their chromatographic
    profile tracks M (r>=0.80) and their apex is within two scans. This prevents
    an unrelated isotope-window ion from creating a false shoulder/tail.
    """
    ch=[np.asarray(x,float) for x in channels]
    mono=ch[0]
    if mono.size==0:
        return mono.copy(), [True,False,False,False]
    p=int(np.argmax(_light_smooth(mono)))
    # Local comparison window around the actual feature, not the entire preview.
    lo=max(0,p-8); hi=min(len(mono),p+9)
    keep=[True]
    total=mono.copy()
    sm0=_light_smooth(mono)
    for y in ch[1:]:
        sy=_light_smooth(y)
        r=max(0.0,_corr(sm0[lo:hi],sy[lo:hi]))
        py=int(np.argmax(sy[lo:hi]))+lo if hi>lo else p
        use=bool(np.max(y)>0 and r>=0.80 and abs(py-p)<=2)
        keep.append(use)
        if use:
            total += y
    return total, keep


def extract_feature_xics(mzml_path, features, ppm=10.0, rt_half_window=0.8, smooth_window=3, extraction_mode='centroid_sum'):
    """Extract +H MS1 feature chromatograms for display/export.

    The display trace uses the monoisotopic channel plus only chromatographically
    coherent M+1..M+3 channels.  No MS2 data are read.  The returned `raw` trace
    is the unsmoothed accepted-isotope sum using the selected centroid-window rule; `smooth` is only a light one-scan
    detection/diagnostic filter. A wide local RT neighbourhood is extracted so
    detected peak boundaries can never truncate the displayed peak.  `mono_raw` is retained for diagnostics.
    """
    validate_mode(extraction_mode)
    feats=list(features); out=[]
    for f in feats:
        apex=float(f['rt'])
        # Display/export XIC must never be clipped by the detected peak boundaries.
        # Extract a generous symmetric neighbourhood first; peak boundaries are
        # metadata only and are never allowed to crop the visible chromatogram.
        half=max(4.0, float(rt_half_window))
        out.append({'rt':[],'iso_raw':[[],[],[],[]], 'spec_mz':np.array([]),
                    'spec_int':np.array([]),'spec_rt':np.nan,'_spec_dt':np.inf,'_half':half})
    # Read once. Select each nearest spectrum once, and batch identical target
    # windows per scan. Native inclusive centroid sums and display smoothing
    # are unchanged; no feature or weak channel is dropped.
    scans=list(iter_ms1(mzml_path));times=np.asarray([s[0] for s in scans],float)
    apices=np.asarray([float(f['rt']) for f in feats])
    targets=np.asarray([float(f['observed_mz']) for f in feats])
    charges=np.asarray([max(1,min(3,int(f.get('charge',1)))) for f in feats])
    centers=targets[:,None]+np.arange(4)[None,:]*C13/charges[:,None] if feats else np.empty((0,4))
    for i,f in enumerate(feats):
        if not len(times):continue
        j=int(np.argmin(abs(times-apices[i])));rt,mz,inten=scans[j]
        slo=np.searchsorted(mz,targets[i]-4.,'left');shi=np.searchsorted(mz,targets[i]+4.,'right')
        out[i]['spec_mz']=np.asarray(mz[slo:shi],float).copy();out[i]['spec_int']=np.asarray(inten[slo:shi],float).copy();out[i]['spec_rt']=float(rt)
    for rt,mz,inten in scans:
        active=np.flatnonzero(abs(apices-rt)<=max(4.,float(rt_half_window)))
        if not len(active):continue
        unique,inverse=np.unique(centers[active].reshape(-1),return_inverse=True)
        values=_display_intensities(mz,inten,unique,ppm,extraction_mode)[inverse].reshape(-1,4)
        for i,channels in zip(active,values):
            out[i]['rt'].append(float(rt))
            for k,value in enumerate(channels):out[i]['iso_raw'][k].append(float(value))
    for d in out:
        d['rt']=np.asarray(d['rt'],float)
        channels=[np.asarray(x,float) for x in d.pop('iso_raw')]
        raw,keep=_feature_trace(channels)
        d['mono_raw']=channels[0]
        d['raw']=raw
        d['smooth']=_light_smooth(raw)
        d['isotope_channels_used']=keep
        d['extraction_mode']=extraction_mode
        d['extraction_ppm']=float(ppm)
        d.pop('_spec_dt',None); d.pop('_half',None)
    return out
