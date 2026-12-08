"""Independent GD peak finder. Original algorithm: core/dia_peak_detection.py."""
import numpy as np
from ._common import parser

def detect(rt, intensity, min_height=0., relative_height_pct=0.):
    from glycanextract.core.dia_peak_detection import detect_gd_peaks
    idx,sm=detect_gd_peaks(intensity,rt,min_height,relative_height_pct)
    return idx, sm

def main():
    a=parser(__doc__);a.add_argument('--csv',help='Input CSV with rt and intensity columns');a.add_argument('--output',help='Output peaks CSV');a.add_argument('--min-height',type=float,default=0.);a.add_argument('--relative-height-pct',type=float,default=0.);x=a.parse_args()
    if x.self_test:
        rt=np.arange(0,2,.02);y=np.exp(-.5*((rt-.65)/.08)**2)*100+np.exp(-.5*((rt-1.35)/.08)**2)*60
    else:
        if not x.csv: a.error('--csv is required unless --self-test')
        import pandas as pd
        df=pd.read_csv(x.csv);rt=df['rt'].to_numpy(float);y=df['intensity'].to_numpy(float)
    idx,sm=detect(rt,y,x.min_height,x.relative_height_pct)
    import pandas as pd
    out=pd.DataFrame({'index':idx,'rt':np.asarray(rt)[idx],'height':np.asarray(y)[idx],'smoothed_height':sm[idx]})
    if x.output:out.to_csv(x.output,index=False)
    else:print(out.to_csv(index=False),end='')
    if x.self_test:assert len(idx)==2, 'Expected two distinct peaks'
if __name__=='__main__':main()
