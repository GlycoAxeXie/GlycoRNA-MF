"""RNA-DIA-only product-ion Volume; identity/diagnostic/scoring code stays native.

Use the confirmed RNA product and its selected isolation window. Peak detection
and Volume integration reuse existing implementations, with measured MS2 RTs
and product intensities as inputs. MS1 Peak Area/Height remain native fields.
"""
import numpy as np
from .dia_selection import window_key

RNA_DIA_STAGE='after_ms2_assignment:MS2_quant_MS1+MS2_display_DIA'


def product_trace(scans,row,method,quantitation=False):
    from .rna_mode import select_rna_ms2
    from .rna_rules import PeakScanView
    from .rna_chromatographic_identity import diagnostic_signal
    apex=float(row['rt']);target=float(row['theoretical_mz'])
    product=float(row.get('rna_product_theoretical_mz',row.get('product_mz',float('nan'))))
    ppm=float(method.get('ms2_fragment_ppm',20))
    mode=str(method.get('ms2_mode','DIA')).upper()
    selected=select_rna_ms2(PeakScanView(scans,row),apex,target,int(row['charge']),mode,
        float(method.get('dda_ms2_window_min',1)),float(method.get('dia_ms2_window_sec',10)),
        float(method.get('ms2_precursor_ppm',20)),product,ppm)
    if not selected:return np.array([]),np.array([]),product
    key=window_key(selected[0]['scan'])
    start=min(float(row.get('peak_start_rt',apex)),float(row.get('rna_display_rt_start',apex)))
    end=max(float(row.get('peak_end_rt',apex)),float(row.get('rna_display_rt_end',apex)))
    margin=max(.5,.5*(end-start))
    pool=getattr(scans,'timed',scans)
    def extract_signal(s):
        if quantitation:
            # RNA MS2 area uses the complete fixed +/-100 ppm mass channel.
            # Identity still uses the configured ppm in select_rna_ms2 above;
            # diagnostic admission and display callers retain their old path.
            mz=np.asarray(s.mz);intensity=np.asarray(s.intensity)
            width=product*100.e-6
            return float(np.sum(intensity[(mz>=product-width)&(mz<=product+width)],dtype=float))
        return diagnostic_signal(s,product,ppm,.001,max(100.,ppm))[0]
    # The selected isolation/precursor identity is unchanged. Search outside
    # the MS1 interval so MS2 obtains its own actual start/end, within method RT.
    def matched(s):
        if not method.get('full_rt',True) and not float(method.get('rt_min',0))<=s.rt<=float(method.get('rt_max',60)):return False
        if mode=='DIA':return window_key(s)==key
        return (s.precursor_mz is not None and abs(s.precursor_mz-target)<=target*float(method.get('ms2_precursor_ppm',20))*1e-6
                and s.selected_charge in (None,int(row['charge'])))
    available=[s for s in pool if matched(s)]
    eligible=[s for s in available if start-margin<=s.rt<=end+margin]
    while eligible:
        test=np.asarray([extract_signal(s) for s in eligible],float)
        threshold=max(float(np.quantile(test,.05))+3.,float(test.max(initial=0.))*.02)
        left=min(s.rt for s in eligible);right=max(s.rt for s in eligible)
        widen_left=bool(np.all(test[:min(3,len(test))]>threshold))
        widen_right=bool(np.all(test[-min(3,len(test)):]>threshold))
        expanded=[s for s in available if (left-margin if widen_left else left)<=s.rt<=(right+margin if widen_right else right)]
        if len(expanded)<=len(eligible):break
        eligible=expanded;margin*=2.
    eligible.sort(key=lambda s:(s.rt,s.native_id))
    times=np.asarray([s.rt for s in eligible],float)
    values=np.asarray([extract_signal(s) for s in eligible],float)
    # Repeated-time spectra are not additional time intervals or summed signal.
    unique,inverse=np.unique(times,return_inverse=True);signal=np.zeros(len(unique))
    np.maximum.at(signal,inverse,values)
    return unique,signal,product


def integrate_product(times,signal,row,product):
    from .dia_peak_detection import detect_gd_peaks
    from .rna_peak_boundaries import integrate_signal
    if len(times)<3 or not np.any(signal>0):return None
    peaks,_=detect_gd_peaks(signal,times)
    if not len(peaks):return None
    p=min(peaks,key=lambda i:(abs(times[i]-float(row['rt'])),i))
    # Preserve the native integrator's local apex selection; replace bounds
    # only, rather than changing the reported quantitative peak RT.
    from scipy.ndimage import gaussian_filter1d
    smooth=gaussian_filter1d(np.asarray(signal,float),.65)
    lo=max(0,p-1);hi=min(len(signal),p+2);p=lo+int(np.argmax(smooth[lo:hi]))
    corrected=gaussian_filter1d(np.maximum(signal-.45*np.quantile(signal,.05),0.),.65)
    lo=max(0,p-1);hi=min(len(signal),p+2);p=lo+int(np.argmax(corrected[lo:hi]))
    # One diagnostic ion is one measured channel. No theoretical isotope rescue
    # or glycan calibration is applied to MS2 signal.
    integrated=integrate_signal(times,signal,float(times[p]))
    if integrated is None:return None
    bounds,area=integrated
    l,r=bounds['left'],bounds['right']
    result=dict(volume=area,quant_height=float(np.max(signal[max(0,p-1):min(len(signal),p+2)])),
        quant_rt_start=bounds['start'],quant_rt_end=bounds['end'],quant_apex_rt=float(times[p]),
        quant_ion_details=__import__('json').dumps([dict(charge=1,isotope=0,mz=product,volume=area,rt_start=bounds['start'],rt_end=bounds['end'])]))
    result['quant_ions']='MS2:Product@%.6f'%product
    result['quant_ion_count']=1
    return result


def quantify_ms2(mzml,candidates,rows,method):
    from .ms2 import read_ms2
    from .diagnostics import MS2Index
    scans=MS2Index(read_ms2(mzml))
    for candidate,row in zip(candidates,rows):
        times,signal,product=product_trace(scans,row,method,quantitation=True)
        result=integrate_product(times,signal,row,product)
        if result is None:
            # No MS1 fallback. Preserve the candidate and report zero MS2 Volume.
            result=dict(volume=0.,quant_height=0.,quant_ion_count=0,quant_ions='',
                quant_ion_details='[]',quant_rt_start=float(row['peak_start_rt']),
                quant_rt_end=float(row['peak_end_rt']),quant_apex_rt=float(row['rt']))
        for key,value in result.items():
            if key=='quant_ion_details':
                candidate._quant_ion_details=value
            elif key=='volume' or key.startswith('quant_'):
                setattr(candidate,key,value)
        # A single measured product channel is the complete MS2 quantitative
        # signal. Its baseline-corrected area and molecular Volume coincide.
        candidate.peak_area=float(result['volume'])
        candidate.quant_mode='rna_dia_ms2_product'
    total=sum(max(0.,c.volume) for c in candidates) or 1.
    sums={}
    for c in candidates:sums[c.code]=sums.get(c.code,0.)+max(0.,c.volume)
    for c in candidates:
        c.relative_abundance_pct=100.*max(0.,c.volume)/total
        c.summed_glycan_volume=sums[c.code]
        c.summed_glycan_relative_pct=100.*sums[c.code]/total
    area_sums={}
    for c in candidates:area_sums[c.code]=area_sums.get(c.code,0.)+max(0.,c.peak_area)
    for c in candidates:c.summed_glycan_peak_area=area_sums[c.code]


def add_ms2_volume(mzml,candidates,rows,method):
    """Add independently integrated product-ion Volume to native MS1 Volume."""
    from .ms2 import read_ms2
    from .diagnostics import MS2Index
    scans=MS2Index(read_ms2(mzml))
    for candidate,row in zip(candidates,rows):
        times,signal,product=product_trace(scans,row,method)
        result=integrate_product(times,signal,row,product)
        ms2_volume=max(0.,float(result['volume'])) if result is not None else 0.
        candidate.volume=max(0.,float(candidate.volume))+ms2_volume
    total=sum(max(0.,c.volume) for c in candidates) or 1.
    sums={}
    for c in candidates:sums[c.code]=sums.get(c.code,0.)+max(0.,c.volume)
    for c in candidates:
        c.relative_abundance_pct=100.*max(0.,c.volume)/total
        c.summed_glycan_volume=sums[c.code]
        c.summed_glycan_relative_pct=100.*sums[c.code]/total


def add_ms2_display_traces(mzml,rows,traces,method):
    """Add the measured MS2 product trace on each MS1 display time axis."""
    from .ms2 import read_ms2
    from .diagnostics import MS2Index
    from .xic import _light_smooth
    scans=MS2Index(read_ms2(mzml))
    for row,trace in zip(rows,traces):
        if row.get('rna_quant_stage') not in ('after_ms2_assignment:MS1+MS2_DIA',RNA_DIA_STAGE,'after_ms2_assignment:MS1_quant_MS1+MS2_display_DDA'):continue
        times,signal,product=product_trace(scans,row,method)
        if str(method.get('ms2_mode','DIA')).upper()=='DDA' and 0<len(times)<3:
            # Sparse DDA evidence is display-only; it never becomes a made-up
            # quantitative MS2 peak or changes the MS1 quantitative source.
            rt=np.asarray(trace['rt'],float);addition=np.zeros(len(rt))
            if len(times)==1:
                if len(rt) and rt[0]<=times[0]<=rt[-1]:addition[int(np.argmin(abs(rt-times[0])))]=signal[0]
            else:addition=np.interp(rt,times,signal,left=0.,right=0.)
            trace['raw']=np.asarray(trace['raw'],float)+addition
            trace['smooth']=_light_smooth(trace['raw'])
            continue
        if len(times)<2:continue
        result=integrate_product(times,signal,row,product)
        if result is None:continue
        signal=np.maximum(signal-.45*np.quantile(signal,.05),0.)
        start=float(result['quant_rt_start']);end=float(result['quant_rt_end'])
        signal=np.where((times>=start)&(times<=end),signal,0.)
        rt=np.asarray(trace['rt'],float)
        trace['raw']=np.asarray(trace['raw'],float)+np.interp(rt,times,signal,left=0.,right=0.)
        trace['smooth']=_light_smooth(trace['raw'])


def display_traces(mzml,rows,traces,method):
    """Native MS2 peak shape with its displayed maximum equal to MS2 Volume.

    Spectrum arrays stay MS1 for the existing isotope panel. The plotted
    ordinate is an explicitly Volume-scaled shape, not raw fragment counts.
    """
    from .ms2 import read_ms2
    from .diagnostics import MS2Index
    from .xic import _light_smooth
    scans=MS2Index(read_ms2(mzml))
    for row,trace in zip(rows,traces):
        if row.get('rna_quant_stage')!='after_ms2_assignment:MS2_DIA':continue
        t,y,_=product_trace(scans,row,method)
        if len(y):y=np.maximum(y-.45*np.quantile(y,.05),0.)
        volume=float(row.get('volume',0.))
        start=float(row.get('quant_rt_start',row['peak_start_rt']));end=float(row.get('quant_rt_end',row['peak_end_rt']))
        y=np.where((t>=start)&(t<=end),y,0.)
        maximum=float(y.max(initial=0.))
        y=y*(volume/maximum) if maximum>0 and np.isfinite(volume) and volume>0 else np.zeros_like(y)
        trace.update(rt=t,raw=y,mono_raw=y.copy(),smooth=_light_smooth(y))
