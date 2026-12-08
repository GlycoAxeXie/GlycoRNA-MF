"""Exact batched extraction: same inclusive windows, sums and weighted m/z."""
import numpy as np
from collections import OrderedDict

def _sparse_targets(scans,targets,ppm,mode):
    """Index nonempty target windows in one scan pass when dense arrays are large."""
    hits=[[] for _ in targets]
    tol=targets*ppm*1e-6
    for scan_index,(_,mz,it) in enumerate(scans):
        lo=np.searchsorted(mz,np.nextafter(targets-tol,-np.inf),'left')
        hi=np.searchsorted(mz,np.nextafter(targets+tol,np.inf),'right')
        for j in np.flatnonzero(hi>lo):
            a,b=int(lo[j]),int(hi[j]);seg=np.asarray(it[a:b],float)
            if mode=='strongest':
                k=int(seg.argmax());value=float(seg[k]);observed=float(mz[a+k])
            else:
                value=float(seg.sum())
                observed=float(np.dot(mz[a:b],seg)/value) if value>0 else float('nan')
            hits[int(j)].append((scan_index,value,observed))
    return hits

def _sparse_column(hits,n):
    intensity=np.zeros(n);observed=np.full(n,np.nan)
    for i,value,mz in hits:
        intensity[i]=value;observed[i]=mz
    return intensity,observed

def install(pipeline,library_path,charges,ppm,mode='centroid_sum',force_sparse=False,include_m_minus1=True):
    rows=pipeline.load_library(library_path)
    targets=[]
    for _,_,_,mass in rows:
        for z in charges:
            t=(mass+z*pipeline.PROTON)/z;sp=pipeline.C13/z
            targets.extend([t,t+sp,t+2*sp,t+3*sp]+([t-sp] if include_m_minus1 else []))
    targets=np.unique(np.array(targets,float));lookup={float(t):i for i,t in enumerate(targets)}
    original=pipeline._trace;state={}
    def trace(scans,target,tolerance=10,extraction_mode='centroid_sum',**kwargs):
        tolerance=kwargs.get('ppm',tolerance)
        if float(target) not in lookup or tolerance!=ppm or extraction_mode!=mode:
            return original(scans,target,tolerance,extraction_mode)
        if force_sparse or len(scans)*len(targets)*16>512_000_000:
            if state.get('sparse_scans') is not scans:
                state.clear();state['sparse_scans']=scans
                state['sparse_hits']=_sparse_targets(scans,targets,ppm,mode)
                state['sparse_dense']=OrderedDict()
            j=lookup[float(target)];columns=state['sparse_dense']
            if j not in columns:
                columns[j]=_sparse_column(state['sparse_hits'][j],len(scans))
                while len(columns)*len(scans)*16>128_000_000:
                    columns.popitem(last=False)
            else:columns.move_to_end(j)
            y,obs=columns[j]
            return y.copy(),obs.copy()
        if state.get('scans') is not scans:
            ys=np.zeros((len(scans),len(targets)));obs=np.full_like(ys,np.nan)
            tol=targets*ppm*1e-6
            for i,(_,mz,it) in enumerate(scans):
                lo=np.searchsorted(mz,np.nextafter(targets-tol,-np.inf),'left')
                hi=np.searchsorted(mz,np.nextafter(targets+tol,np.inf),'right')
                counts=hi-lo;single=np.flatnonzero(counts==1);v=it[lo[single]]
                ys[i,single]=v
                if mode=='strongest':obs[i,single]=mz[lo[single]]
                else:
                    positive=v>0;j=single[positive];obs[i,j]=(mz[lo[j]]*it[lo[j]])/it[lo[j]]
                for j in np.flatnonzero(counts>1):
                    a,b=lo[j],hi[j];seg=np.asarray(it[a:b],float)
                    if mode=='strongest':
                        k=int(seg.argmax());ys[i,j]=seg[k];obs[i,j]=mz[a+k]
                    else:
                        total=float(seg.sum());ys[i,j]=total
                        if total>0:obs[i,j]=float(np.dot(mz[a:b],seg)/total)
            state.update(scans=scans,ys=ys,obs=obs)
        j=lookup[float(target)]
        return state['ys'][:,j].copy(),state['obs'][:,j].copy()
    pipeline._trace=trace
    return state.clear
