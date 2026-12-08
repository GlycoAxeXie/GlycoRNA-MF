"""GlycoRNA-only measured M+1 admission, with native extraction/spacing tolerances."""
import numpy as np


def has_m1(m,m1,observed,observed_m1,target,spacing,ppm,left,right,tolerance_mz,tolerance_ppm):
    region=slice(int(left),int(right)+1)
    m,m1,observed,observed_m1=[np.asarray(x)[region] for x in (m,m1,observed,observed_m1)]
    # Match the existing precursor/isotope extraction and native spacing check.
    limit=max(float(tolerance_mz),float(target)*float(tolerance_ppm)*1e-6)
    valid=(m>0)&(m1>0)&np.isfinite(observed)&np.isfinite(observed_m1)
    valid&=abs(observed-target)<=target*ppm*1e-6
    valid&=abs(observed_m1-(target+spacing))<=(target+spacing)*ppm*1e-6
    valid&=abs(observed_m1-observed-spacing)<=limit
    return bool(valid.any())
