"""RNA ownership from one selected precursor/window-matched MS2 and MS1 envelopes.

No cross-product intensity competition, no RT shifting, and no
quantitative calculations. RNA precursor evidence has no fixed isotope intensity ratio gate.
"""
import numpy as np
from .rna_isotope_identity import (load_competitor_library,competitors,
    precursor_evidence,spectral_peak,product_scan_evidence)
from .rna_signal_quality import isotope_trace_quality
from .pipeline import load_ms1,_trace,_theoretical_envelope,_formula_composition,C13
from .rna_mode import select_rna_ms2


def add_nearest_evidence(df,scans,mzml,method,library_path):
    t,ms1=load_ms1(mzml,None if method.get('full_rt',True) else method.get('rt_min'),None if method.get('full_rt',True) else method.get('rt_max'),None if method.get('full_mz',True) else method.get('mz_min'),None if method.get('full_mz',True) else method.get('mz_max'))
    # The profile flag is read from source metadata, never inferred from noise.
    import xml.etree.ElementTree as ET
    from .mzml import _cv
    profile=False
    for _,elem in ET.iterparse(str(mzml),events=('end',)):
        if elem.tag.endswith('spectrum'):
            level=_cv(elem,'MS:1000511')
            if level is not None and level.attrib.get('value')=='1':
                profile=_cv(elem,'MS:1000128') is not None;break
            elem.clear()
    library=load_competitor_library(library_path);traces={};guards={};products={};records=[];weighted_cache={};ownership_cache={}
    ppm=float(method.get('ms1_mass_error_ppm',10));fppm=float(method.get('ms2_fragment_ppm',20));precppm=float(method.get('ms2_precursor_ppm',20));relative=.001
    mode=str(method.get('ms2_mode','DIA')).upper()
    for _,row in df.iterrows():
        target=float(row.theoretical_mz);z=int(row.charge);apex=float(row.rt);start=float(row.peak_start_rt);end=float(row.peak_end_rt);product=float(row.rna_product_theoretical_mz)
        ys=[]
        for k in range(2):
            m=target+k*C13/z
            if m not in traces:traces[m]=_trace(ms1,m,ppm)[0]
            ys.append(traces[m])
        key=(target,z,str(row.rna_formula),apex,start,end)
        if key not in guards:
            theory=_theoretical_envelope(str(row.code),3,composition=_formula_composition(str(row.rna_formula)))
            quality=isotope_trace_quality(t,ys,theory,apex,start,end)
            ids=quality.pop('_rna_isotope_valid_scan_indices')
            from .rna_optional_isotopes import optional_precursor_evidence
            quality.update(optional_precursor_evidence(t,ms1,ids,target,z,ppm,profile,method,apex))
            c=competitors(library,target,charges=(1,),ppm=ppm)
            guard,_=precursor_evidence([(*s,profile) for s in ms1],target,apex,start,end,c,ppm)
            # Independently resolved coeluters are retained unless a confirmed
            # shared-source alias is demonstrated by the existing identity checks.
            if bool(row.get('near_mass_excluded',False)):
                guard['rna_isotope_competition_pass']=False
                guard['rna_isotope_reason']=str(row.get('near_mass_reason','confirmed isotope alias'))
            elif str(row.get('near_mass_independent_evidence','')):
                guard['rna_isotope_competition_pass']=True
                guard['rna_isotope_reason']='independent measured coeluting envelope retained'
            # Complete measured envelopes establish the required local mass peaks.
            guard['rna_ms1_spectral_pass']=quality['rna_ms1_spectral_pass']
            quality.update(guard)
            from .rna_precursor_validation import precursor_validation
            quality.update(precursor_validation(t,ms1,ys,target,z,ppm,profile,method,apex,start,end,float(row.get('isotope_corr_m1',float('nan')))))
            guards[key]=quality
        record=dict(guards[key])
        matches=select_rna_ms2(scans,apex,target,z,mode,float(method.get('dda_ms2_window_min',1)),float(method.get('dia_ms2_window_sec',10)),precppm,product,fppm)
        if product not in products:products[product]=competitors(library,product,product=True,charges=(1,),ppm=fppm)
        from .rna_weighted_mass import scan_product,feature_product
        selected=matches[0]['scan'] if matches else None
        from .dia_selection import window_key
        wkey=(target,z,product,window_key(selected) if mode=='DIA' and selected is not None else None)
        if wkey not in weighted_cache:
            eligible=[]
            for scan in scans.timed:
                if mode=='DIA':
                    ok=selected is not None and window_key(scan)==window_key(selected)
                else:
                    ok=scan.precursor_mz is not None and abs(scan.precursor_mz-target)<=target*precppm*1e-6 and scan.selected_charge in (None,z)
                if ok:eligible.append(scan)
            checks=[scan_product(scan,product,products[product],fppm,relative,precppm,use_full_peak_intensity=(mode=='DIA')) for scan in eligible]
            weighted_cache[wkey]=(eligible,checks)
        eligible,checks=weighted_cache[wkey]
        nearest=matches[0]['scan'] if matches else None
        # DIA identity is evaluated over the complete detected MS1 lobe,
        # restricted above to the exact isolation window selected for this
        # precursor. The nearest scan is only the anchor for product presence;
        # it is not allowed to replace the feature-level weighted mass test.
        anchor=next((check for scan,check in zip(eligible,checks) if scan is nearest),None)
        qualified=bool(anchor is not None and anchor['pass_without_mass'] and np.isfinite(anchor['error_ppm']) and abs(anchor['error_ppm'])<=fppm)
        record['rna_qualified_diagnostic_found']=qualified
        mass=feature_product(eligible,checks,nearest,start,end,fppm)
        from .rna_weak_support import weak_product_support,weak_shape_support
        weak=weak_product_support(eligible,checks,nearest,apex,start,end,fppm,method,mode=mode)
        mass_rescued=not mass['passed'] and weak is not None
        if mass_rescued:mass=weak
        mass_passed=mass['passed'];passed=mass_passed;reason=mass['reason']
        record.update(rna_weak_product_support=weak is not None,
            rna_weak_mass_rescued=mass_rescued,rna_weak_shape_rescued=False,
            rna_weak_support_scans=weak['scan_count'] if weak is not None else 0,
            rna_weak_support_anchor_rt=weak['anchor_rt'] if weak is not None else np.nan)
        from .rna_peak_ownership import peak_ownership
        ownership=dict(rna_peak_shape_pass=False,rna_peak_shape_correlation=0.,rna_peak_fragment_apex_rt=np.nan,rna_peak_background=np.nan,rna_peak_core_start=np.nan,rna_peak_core_end=np.nan,rna_peak_ms1_background_ceiling=np.nan,rna_peak_shape_reason='mass/intensity or MS1 eligibility did not pass')
        if mass_passed and mode=='DIA' and record['rna_ms1_quality_pass'] and record['rna_isotope_competition_pass']:
            if wkey not in ownership_cache:
                from .rna_chromatographic_identity import diagnostic_signal
                search_ppm=max(100.,fppm) if mode=='DIA' else fppm
                ownership_cache[wkey]=(np.array([s.rt for s in eligible]),np.array([diagnostic_signal(s,product,fppm,relative,search_ppm)[0] for s in eligible]))
            ft,fy=ownership_cache[wkey]
            ownership=peak_ownership(t,ys[0],ft,fy,apex,start,end,float(method.get('rna_min_peak_shape_correlation',.6)))
            if not ownership['rna_peak_shape_pass'] and weak is not None:
                ownership=weak_shape_support(ownership,t,ys[0],ft,fy,apex,start,end,method)
                record['rna_weak_shape_rescued']=bool(ownership['rna_peak_shape_pass'])
            passed=bool(ownership['rna_peak_shape_pass'])
            if not passed:reason=ownership['rna_peak_shape_reason']
        elif mass_passed and mode=='DIA':
            passed=False;reason='MS1 eligibility fails before peak ownership'
        elif mass_passed:
            ownership['rna_peak_shape_reason']='DDA retains its existing nearest-spectrum identification; new chromatographic guard validated for DIA only'
        record['rna_weak_peak_rescued']=bool(passed and (record['rna_weak_mass_rescued'] or record['rna_weak_shape_rescued']))
        record.update(ownership)
        record.update(rna_ms2_weighted_mass_error_ppm=mass['error_ppm'],rna_ms2_weighted_mz=mass['weighted_mz'],rna_ms2_weighted_mass_scans=mass['scan_count'],rna_ms2_nearest_mass_error_ppm=mass['nearest_error_ppm'],rna_ms2_nearest_relative_intensity=mass['nearest_relative_intensity'])
        record.update(rna_ms2_shape_pass=passed,rna_ms2_shape_reason=reason,
            rna_ms2_matched_scans=int(bool(matches)),rna_ms2_independent_peak_scans=int(passed),
            rna_ms2_selected_scan_id=weak['anchor_id'] if mass_rescued else matches[0]['scan'].native_id if matches else '',
            rna_ms2_selected_rt=weak['anchor_rt'] if mass_rescued else matches[0]['scan'].rt if matches else np.nan,
            rna_ms2_fragment_apex_rt=(matches[0]['scan'].rt if matches else np.nan) if mode!='DIA' else ownership['rna_peak_fragment_apex_rt'],
            rna_diagnostic_peak_count=int(passed),rna_diagnostic_found=passed,
            rna_diagnostic_ions='Product [%.6f]'%product if passed else '',
            rna_diagnostic_max_intensity=mass['total_signal'] if passed else 0.,
            rna_diagnostic_hits=('weighted_mz=%.6f; n=%d; nearest=%s'%(mass['weighted_mz'],mass['scan_count'],matches[0]['scan'].native_id)) if passed else '',
            rna_nearest_diagnostic_peak_count=int(passed))
        from .rna_isotope_coelution import enforce_isotope_coelution
        record=enforce_isotope_coelution(record,row,method,mode)
        record['rna_weak_peak_rescued']=bool(record['rna_weak_peak_rescued'] and record['rna_ms2_shape_pass'])
        from .rna_precursor_validation import finalize_validation
        record=finalize_validation(record)
        records.append(record)
    out=df.copy();out['rna_min_isotope_cosine_for_assignment']=float(method.get('rna_min_isotope_cosine_for_assignment',.90))
    for k in dict.fromkeys(k for r in records for k in r):out[k]=[r.get(k,np.nan) for r in records]
    return out
