"""Independent representative-charge monoisotopic Peak Area, v0.84 unchanged rules."""
import numpy as np
from ._common import parser

def calculate(rt, intensity, apex_rt):
    # Port of the *exact* single-ion area block from core/quantitation.py.
    from glycanextract.core.quantitation import _smooth
    rt=np.asarray(rt,float); reptrace=np.asarray(intensity,float)
    if len(rt)<3 or len(rt)!=len(reptrace):raise ValueError('At least 3 paired points required')
    if np.any(np.diff(rt)<=0) or not np.isfinite(reptrace).all():raise ValueError('RT must increase and intensities must be finite')
    ref=_smooth(reptrace);p=int(np.argmin(abs(rt-float(apex_rt))))
    q0=max(0,p-3);q1=min(len(rt),p+4);p=q0+int(np.argmax(ref[q0:q1]))
    repsm=_smooth(reptrace);ap=max(0,p-2)+int(np.argmax(repsm[max(0,p-2):min(len(repsm),p+3)]))
    apk=max(float(repsm[ap]),1.0);al=ar=ap
    while al>0 and repsm[al-1]>apk*.15:
        if al<ap-1 and repsm[al-1]>repsm[al]*1.8:break
        al-=1
    while ar<len(repsm)-1 and repsm[ar+1]>apk*.15:
        if ar>ap+1 and repsm[ar+1]>repsm[ar]*1.8:break
        ar+=1
    al=max(0,min(al,ap-1));ar=min(len(rt)-1,max(ar,ap+1))
    if ar>al:
        ay=np.maximum(reptrace[al:ar+1]-float(np.min(reptrace[al:ar+1])),0.)
        area=float(np.trapezoid(ay,rt[al:ar+1]*60.))
    else:area=0.
    return {'peak_area':area,'apex_rt':float(rt[ap]),'start_rt':float(rt[al]),'end_rt':float(rt[ar])}

def main():
    a=parser(__doc__);a.add_argument('--csv',help='CSV with rt, intensity');a.add_argument('--apex-rt',type=float);a.add_argument('--output');x=a.parse_args()
    if x.self_test:
        rt=np.arange(0,2,.02);y=np.exp(-.5*((rt-1)/.12)**2)*100;ap=1.
    else:
        if not x.csv or x.apex_rt is None:a.error('--csv and --apex-rt required')
        import pandas as pd
        df=pd.read_csv(x.csv);rt=df.rt.to_numpy(float);y=df.intensity.to_numpy(float);ap=x.apex_rt
    result=calculate(rt,y,ap)
    if x.self_test:assert result['peak_area']>0
    import json
    if x.output:from ._common import save_json;save_json(x.output,result)
    else:print(json.dumps(result,indent=2))
if __name__=='__main__':main()
