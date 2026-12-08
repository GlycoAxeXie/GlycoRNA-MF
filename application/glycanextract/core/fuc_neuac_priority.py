"""Glycan-only 2 Fuc / 1 Neu5Ac competition, independent of code or sample."""
import re
from functools import lru_cache
import numpy as np

@lru_cache(maxsize=4096)
def composition(text):
    parts=re.findall(r'([HNFAGX])(\d+)',str(text))
    if not parts or ''.join(k+v for k,v in parts)!=text or len({k for k,v in parts})!=len(parts):return None
    counts={k:int(v) for k,v in parts}
    return tuple(counts.get(k,0) for k in 'HNFAGX')

def preference(a,b):
    """True if a is the 2-Fuc partner, False if b is; None for other pairs."""
    ca=composition(str(a.get('glycan_composition','')));cb=composition(str(b.get('glycan_composition','')))
    if ca is None or cb is None:return None
    d=tuple(x-y for x,y in zip(ca,cb))
    return True if d==(0,0,2,-1,0,0) else False if d==(0,0,-2,1,0,0) else None

def minus_evidence(rt,minus,mono,start,end):
    """Existing background qualification on the frozen identification interval."""
    left=int(np.searchsorted(rt,start-1e-9));right=int(np.searchsorted(rt,end+1e-9,'right'))
    m=mono[left:right];v=minus[left:right]
    width=max(end-start,.15)
    outer_left=int(np.searchsorted(rt,start-width));outer_right=int(np.searchsorted(rt,end+width,'right'))
    flank=np.concatenate((minus[outer_left:left],minus[right:outer_right]))
    baseline=float(np.median(flank)) if len(flank) else 0.
    noise=max(1.,1.4826*float(np.median(abs(flank-baseline)))) if len(flank) else 1.
    above=v>baseline+3*noise
    active=bool(len(m) and np.max(v,initial=0.)>.01*np.max(m,initial=0.) and len(above)>=3 and np.any(above[:-2]&above[1:-1]&above[2:]))
    return dict(present=active,baseline=baseline,noise=noise,start=float(start),end=float(end))
