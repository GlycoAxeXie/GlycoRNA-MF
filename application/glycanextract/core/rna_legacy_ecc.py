"""Display-only mC_Priority ECC; never used for quantitative exports."""
import numpy as np
from .dia_selection import window_key
RNA_DIA_STAGE="after_ms2_assignment:MS2_quant_MS1+MS2_display_DIA"

def product_trace(scans,row,method):
    from .rna_mode import select_rna_ms2
    from .rna_rules import PeakScanView
    from .rna_chromatographic_identity import diagnostic_signal
    apex=float(row['rt']);target=float(row['theoretical_mz'])
    product=float(row.get('rna_product_theoretical_mz',row.get('product_mz',float('nan'))))
    ppm=float(method.get('ms2_fragment_ppm',20))
    selected=select_rna_ms2(PeakScanView(scans,row),apex,target,int(row['charge']),'DIA',
        float(method.get('dda_ms2_window_min',1)),float(method.get('dia_ms2_window_sec',10)),
        float(method.get('ms2_precursor_ppm',20)),product,ppm)
    if not selected:return np.array([]),np.array([]),product
    key=window_key(selected[0]['scan'])
    start=float(row.get('peak_start_rt',apex));end=float(row.get('peak_end_rt',apex))
    # This is the original identity's RT lobe, not a wider MS2 reassignment.
    pool=getattr(scans,'timed',scans)
    eligible=[s for s in pool if window_key(s)==key and start<=s.rt<=end
              and (method.get('full_rt',True) or float(method.get('rt_min',0))<=s.rt<=float(method.get('rt_max',60)))]
    eligible.sort(key=lambda s:(s.rt,s.native_id))
    times=np.asarray([s.rt for s in eligible],float)
    values=np.asarray([diagnostic_signal(s,product,ppm,.001,max(100.,ppm))[0] for s in eligible],float)
    # Repeated-time spectra are not additional time intervals or summed signal.
    unique,inverse=np.unique(times,return_inverse=True);signal=np.zeros(len(unique))
    np.maximum.at(signal,inverse,values)
    return unique,signal,product

def integrate_product(times,signal,row,product):
    from .dia_peak_detection import detect_gd_peaks
    from .feature_volume import integrate_feature
    if len(times)<3 or not np.any(signal>0):return None
    peaks,_=detect_gd_peaks(signal,times)
    if not len(peaks):return None
    p=min(peaks,key=lambda i:(abs(times[i]-float(row['rt'])),i))
    feature=dict(rt=float(times[p]),charge=1)
    # One diagnostic ion is one measured channel. No theoretical isotope rescue
    # or glycan calibration is applied to MS2 signal.
    result=integrate_feature(feature,times,signal[:,None],np.array([[1.,1.,0.,product]]))
    result['quant_ions']='MS2:Product@%.6f'%product
    result['quant_ion_count']=1
    return result

def add_ms2_display_traces(mzml,rows,traces,method):
    """Add the measured MS2 product trace on each MS1 display time axis."""
    from .ms2 import read_ms2
    from .diagnostics import MS2Index
    from .xic import _light_smooth
    scans=MS2Index(read_ms2(mzml))
    for row,trace in zip(rows,traces):
        if row.get('rna_quant_stage') not in ('after_ms2_assignment:MS1+MS2_DIA',RNA_DIA_STAGE):continue
        times,signal,product=product_trace(scans,row,method)
        if len(times)<2:continue
        result=integrate_product(times,signal,row,product)
        if result is None:continue
        signal=np.maximum(signal-.45*np.quantile(signal,.05),0.)
        start=float(result['quant_rt_start']);end=float(result['quant_rt_end'])
        signal=np.where((times>=start)&(times<=end),signal,0.)
        rt=np.asarray(trace['rt'],float)
        trace['raw']=np.asarray(trace['raw'],float)+np.interp(rt,times,signal,left=0.,right=0.)
        trace['smooth']=_light_smooth(trace['raw'])
