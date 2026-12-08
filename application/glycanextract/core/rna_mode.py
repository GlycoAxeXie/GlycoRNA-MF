"""Separate RNA targeted LC-MS1 extraction; does NOT use glycan scoring/diagnostics.
Input CSV: Name,NeutralMass (optionally Description). Neutral mass in Da.
Mass-to-charge assumes [M-zH]z- or [M+zH]z+, charge magnitude chosen by user.
"""
from __future__ import annotations
import csv
import numpy as np
import pandas as pd
from scipy.signal import find_peaks
from scipy.integrate import trapezoid
from .mzml import iter_ms1
PROTON=1.007276466621

def _targets(csv_path,minimum,maximum,polarity):
    if not 1<=minimum<=maximum<=20:raise ValueError('RNA charges must satisfy 1 <= min <= max <= 20')
    targets=[]
    with open(csv_path,encoding='utf-8-sig',newline='') as f:
        reader=csv.DictReader(f)
        if reader.fieldnames is None:raise ValueError('RNA target CSV requires Name,NeutralMass columns')
        mapping={x.strip().lower().replace(' ',''):x for x in reader.fieldnames}
        name=mapping.get('rnacode') or mapping.get('name') or mapping.get('sequence')
        mass=mapping.get('neutralmass') or mapping.get('mass')
        if not name or not mass:raise ValueError('RNA target CSV requires RNA Code and Neutral Mass (or Name and NeutralMass) columns')
        for row in reader:
            label=row[name].strip()
            if not label:continue
            m=float(row[mass])
            if m<=0:raise ValueError(f'Invalid RNA mass: {label}')
            for z in range(minimum,maximum+1):
                mz=(m+z*PROTON)/z if polarity=='positive' else (m-z*PROTON)/z
                if mz>0:targets.append((label,m,z,mz))
    if not targets:raise ValueError('RNA target CSV contains no valid masses/charges')
    return targets

def extract_rna_targets(mzml,target_csv,min_charge=1,max_charge=3,polarity='negative',ppm=10,rt_min=0,rt_max=60,min_height=1000):
    """Single-isotope EIC targeted peaks, endpoint-subtracted per-peak Area.

    Quantitative Volume is left uncalibrated (NaN): the glycan v0.89 Volume model
    is inapplicable to RNA. Peak Area and relative abundance are measured.
    """
    target=_targets(target_csv,min_charge,max_charge,polarity)
    rt=[]; signals=[[] for _ in target]
    for t,mz,ints in iter_ms1(mzml):
        if not rt_min<=t<=rt_max:continue
        rt.append(t)
        for k,(_,_,_,center) in enumerate(target):
            tol=center*ppm*1e-6
            lo=np.searchsorted(mz,center-tol);hi=np.searchsorted(mz,center+tol,side='right')
            signals[k].append(float(np.sum(ints[lo:hi])))
    rt=np.asarray(rt,dtype=float)
    if len(rt)<5:raise ValueError('Not enough MS1 scans for RNA EIC analysis')
    records=[]
    for k,(label,m,z,mz) in enumerate(target):
        y=np.asarray(signals[k],float)
        peaks,_=find_peaks(y,height=min_height,prominence=min_height/3,distance=3)
        for apex in peaks:
            left=apex;right=apex
            limit=max(0.05*y[apex],float(np.percentile(y,20)))
            while left>0 and y[left-1]<y[left] and y[left-1]>limit:left-=1
            while right<len(y)-1 and y[right+1]<y[right] and y[right+1]>limit:right+=1
            if left==right:
                left=max(0,apex-1);right=min(len(y)-1,apex+1)
            if right-left<2:continue
            local=y[left:right+1];baseline=min(float(local[0]),float(local[-1]))
            net=np.maximum(local-baseline,0)
            area=float(trapezoid(net,rt[left:right+1]*60))
            if area<=0:continue
            records.append(dict(code=label,library_name=label,description='RNA targeted mono-isotope',rt=float(rt[apex]),charge=z,theoretical_mz=mz,observed_mz=mz,ppm=0.,height=float(y[apex]),area=area,peak_area=area,volume=np.nan,quant_rt_start=float(rt[left]),quant_rt_end=float(rt[right]),quant_apex_rt=float(rt[apex]),quant_height=float(y[apex]),peak_start_rt=float(rt[left]),peak_end_rt=float(rt[right]),score=100.,confidence='Targeted EIC (unvalidated)',acceptance_status='Accepted',relative_abundance_pct=0.,instrument_mode='RNA',rna_polarity=polarity))
    df=pd.DataFrame(records)
    if not df.empty:
        total=float(df.peak_area.sum())
        if total>0:df['relative_abundance_pct']=100*df.peak_area/total
    return df


def extract_rna_with_glycan_ms1(mzml, rna_library_csv, method):
    """Use the SAME v1.06 MS1 peak, isotope, scoring, and quantitation engine.

    The seven-column RNA library is adapted to the five-column MS1 library
    schema without altering input masses or molecular formulas. RNA's own
    Product m/z MS2 diagnostic extraction remains separate.
    """
    import csv
    import tempfile
    from pathlib import Path
    from dataclasses import asdict, fields
    import pandas as pd
    import numpy as np
    from . import pipeline

    polarity = str(method.get('rna_polarity','positive')).lower()
    if polarity != 'positive':
        raise ValueError('Shared Glycan v1.06 MS1 scoring currently supports positive [M+zH]z+ ions only. Switch RNA polarity to positive; negative RNA requires separate validated ion/adduct and isotope support.')
    lo=hi=1
    if not (1 <= lo <= hi <= 3):
        raise ValueError('Shared Glycan v1.06 MS1 engine supports RNA charge states 1+ through 3+; set RNA charge range within 1–3.')
    with open(rna_library_csv,encoding='utf-8-sig',newline='') as fp:
        original=list(csv.DictReader(fp))
    from .rna_rules import primary_subtype
    converted=[]
    for r in original:
        name=(r.get('RNA Code') or '').strip()
        mass=(r.get('Neutral Mass') or '').strip()
        formula=(r.get('RNA Formula') or '').strip()
        if name and mass and formula:
            converted.append({'Glycan Code':name,'Glycan Composition':r.get('RNA Composition',''),
              'Glycan Subtype':primary_subtype(r.get('RNA Subtype','')), 'Glycan Formula':formula,'Neutral Mass':mass})
    if not converted: raise ValueError('RNA_Nucleoside.csv has no valid RNA Code / RNA Formula / Neutral Mass rows')
    with tempfile.TemporaryDirectory(prefix='ge_rna_ms1_') as folder:
        adapted=Path(folder)/'rna_ms1_adapter.csv'
        with adapted.open('w',encoding='utf-8-sig',newline='') as fp:
            w=csv.DictWriter(fp,fieldnames=list(converted[0]));w.writeheader();w.writerows(converted)
        full_rt=bool(method.get('full_rt',True));full_mz=bool(method.get('full_mz',True))
        native_quantifier=pipeline._quantify_selected_features
        lobe_metadata={}
        def rna_quantifier(path,pool,ppm,*args,**kwargs):
            # Detection stage only: no integrator runs before MS2 assignment.
            return pool
        pipeline._quantify_selected_features=rna_quantifier
        try:
            candidates=pipeline.analyze(mzml,str(adapted),
                ppm=float(method.get('ppm',10)),
                charges=tuple(range(lo,hi+1)),
                min_height=float(method.get('min_height',0)) if method.get('abs_height_enabled') else 0.,
                relative_height_pct=float(method.get('relative_height_pct',0)) if method.get('rel_height_enabled') else 0.,
                score_threshold=80.,near_mass_method=dict(method,skip_near_mass_filter=True,extraction_mode_type='RNA',m_minus1_enabled=False),
                max_isotope=int(method.get('max_isotope',8)),
                spacing_tolerance_mz=float(method.get('spacing_tolerance_mz',.0015)),
                spacing_tolerance_ppm=float(method.get('spacing_tolerance_ppm',15)),
                ms1_mass_error_ppm=float(method.get('ms1_mass_error_ppm',10)),
                apply_monoisotopic_guard=False,
                rt_min=None if full_rt else float(method.get('rt_min',0)),
                rt_max=None if full_rt else float(method.get('rt_max',60)),
                mz_min=None if full_mz else float(method.get('mz_min',0)),
                mz_max=None if full_mz else float(method.get('mz_max',2000)))
        finally:
            pipeline._quantify_selected_features=native_quantifier
    df=pd.DataFrame([asdict(c) for c in candidates],columns=[f.name for f in fields(pipeline.Candidate)])
    if not df.empty:
        lookup={r['Glycan Code']:r for r in converted}
        df['rna_composition']=df['code'].map(lambda v:lookup.get(v,{}).get('Glycan Composition',''))
        df['rna_subtype']=df['code'].map(lambda v:lookup.get(v,{}).get('Glycan Subtype',''))
        df['rna_library_order']=df['code'].map({row['Glycan Code']:i for i,row in enumerate(converted)})
        df['rna_formula']=df['code'].map(lambda v:lookup.get(v,{}).get('Glycan Formula',''))
        # Preserve the actual requested extraction tolerance in identity checks.
        # Candidate's dataclass default (10 ppm) is not a run setting.
        df['extraction_ppm']=float(method.get('ms1_mass_error_ppm',method.get('ppm',10)))
        df['instrument_mode']='RNA'
        df['rna_polarity']=polarity
        df['feature_id']=np.arange(1,len(df)+1)
        df['cache_index']=np.arange(len(df))
        df['source_file']=Path(mzml).name
        df['library_file']=Path(rna_library_csv).name
        from .rna_rules import consolidate_peaks
        df=consolidate_peaks(df,mzml,float(method.get('ppm',10)),canonical_ms1=True,
            rt_min=None if full_rt else float(method.get('rt_min',0)),
            rt_max=None if full_rt else float(method.get('rt_max',60)),
            mz_min=None if full_mz else float(method.get('mz_min',0)),
            mz_max=None if full_mz else float(method.get('mz_max',2000)))
        # These are MS1 detection coordinates, not quantitative results.
        df['quant_rt_start']=df['peak_start_rt'];df['quant_rt_end']=df['peak_end_rt']
        df['quant_apex_rt']=df['rt'];df['quant_height']=df['height']
        from .ms2 import read_ms2
        scans=read_ms2(mzml) if method.get('extract_ms2_evidence',True) else []
        df=annotate_rna_ms2(df,scans,rna_library_csv,method,polarity,mzml_path=mzml)
        from .rna_rules import candidate_rna_mask,confirmed_rna_mask
        mask=candidate_rna_mask(df)
        print('RNA_MS2_SCAN_CANDIDATE_FILTER',int(mask.sum()),'retained /',len(df),'hypotheses;',int(confirmed_rna_mask(df).sum()),'MS2 assigned',flush=True)
        df=df.loc[mask].copy().reset_index(drop=True)
        df=quantify_assigned_rna(df,mzml,method)
        df['feature_id']=np.arange(1,len(df)+1);df['cache_index']=np.arange(len(df))
    return df


# RNA diagnostic-ion extraction is post-MS1 and does not change the RNA MS1
# extraction, peak detection, or score fields above.
RIBOSE_LOSS_DA = 132.04225873612  # neutral C5H8O4, monoisotopic

def single_charge_mz(mz, charge, polarity='positive'):
    """Convert an observed z-charged precursor to corresponding 1+ / 1- m/z."""
    if int(charge) < 1: raise ValueError('charge must be >= 1')
    return int(charge) * float(mz) - (int(charge)-1) * PROTON * (1 if polarity=='positive' else -1)

def ribose_loss_mz(precursor_mz, charge, polarity='positive'):
    """Convert z to 1 first, then remove neutral C5H8O4."""
    return single_charge_mz(precursor_mz, charge, polarity) - RIBOSE_LOSS_DA

def load_rna_product_library(path):
    """Read RNA-specific 7-column ion library; preserve the product list verbatim."""
    products={}
    with open(path,encoding='utf-8-sig',newline='') as handle:
        for row in csv.DictReader(handle):
            code=(row.get('RNA Code') or '').strip()
            value=(row.get('Product m/z') or '').strip()
            if code and value:
                products[code]={
                    'rna_subtype':(row.get('RNA Subtype') or '').strip(),
                    'rna_composition':(row.get('RNA Composition') or '').strip(),
                    'rna_formula':(row.get('RNA Formula') or '').strip(),
                    'product_formula':(row.get('Product Formula') or '').strip(),
                    'product_mz':float(value),
                }
    if not products:raise ValueError('RNA_Nucleoside library has no Product m/z targets')
    return products

def rna_relative_threshold(value=.001):
    """Fraction of the spectrum base peak; RNA evidence always requires >0.1%."""
    return .001


def rna_peak_rt(row):
    """Use the same finalized quantitative apex that RNA Final exports."""
    import math
    try:apex=float(row.get('quant_apex_rt',0))
    except (TypeError,ValueError):apex=0
    return apex if math.isfinite(apex) and apex>0 else float(row.get('rt',0))


def select_rna_ms2(scans,rt,precursor_mz,charge,mode='DDA',dda_minutes=1.,dia_seconds=10.,precursor_ppm=20.,product_mz=None,fragment_ppm=20.):
    """DDA chooses the nearest scan; DIA searches forward in the nearest isolation window."""
    mode=str(mode).upper()
    if mode=='DIA' and product_mz is not None:
        from .dia_selection import dia_forward_scans
        from .rna_diagnostic_admission import has_qualified_diagnostic
        chain=dia_forward_scans(scans,float(rt),float(precursor_mz),dia_seconds)
        scan=next((scan for scan in chain if has_qualified_diagnostic(scan,float(product_mz),fragment_ppm,.001,mode)),None)
        return [{'scan':scan}] if scan is not None else []
    if mode not in ('DDA','DIA'):raise ValueError('mode must be DDA or DIA')
    limit=float(dda_minutes) if mode=='DDA' else float(dia_seconds)/60.
    pool=scans.for_feature(float(rt),float(precursor_mz),mode,limit,precursor_ppm) if hasattr(scans,'for_feature') else scans
    eligible=[]
    for scan in pool:
        gap=abs(float(scan.rt)-float(rt))
        if gap>limit:continue
        if mode=='DDA':
            if scan.precursor_mz is None or scan.selected_charge not in (None,int(charge)):continue
            error=abs(float(scan.precursor_mz)-precursor_mz)/precursor_mz*1e6
            if error>precursor_ppm:continue
        else:
            if scan.isolation_lower is None or scan.isolation_upper is None or not scan.isolation_lower<=precursor_mz<=scan.isolation_upper:continue
            error=0.
        eligible.append((gap,error,scan.native_id,scan))
    if not eligible:return []
    scan=min(eligible,key=lambda v:v[:3])[3]
    if product_mz is not None:
        from .rna_diagnostic_admission import has_qualified_diagnostic
        if not has_qualified_diagnostic(scan,float(product_mz),fragment_ppm,.001,mode):return []
    return [{'scan':scan}]


def match_rna_ms2(scans, rt, precursor_mz, charge, entry, mode='DDA',
                  polarity='positive', dda_minutes=1.0, dia_seconds=10.,
                  precursor_ppm=20.,fragment_ppm=20.,min_relative_intensity=.001):
    """Find product ions only in qualifying MS2 scans; never change MS1 scores.

    DDA matches selected precursor; DIA requires isolation-window membership.
    The seven-column library's Product m/z is the detection target, NOT
    the glycan oxonium list. The de-ribosylated precursor m/z is also recorded
    as a diagnostic cross-check (not forcibly equated with pseudouridine ions).
    """
    import numpy as np
    min_relative_intensity=rna_relative_threshold(min_relative_intensity)
    predicted=ribose_loss_mz(precursor_mz,charge,polarity)
    product=float(entry['product_mz'])
    # use pre-existing precursor/time matching without inheriting glycan fragments
    matching=select_rna_ms2(scans,rt,precursor_mz,charge,mode,dda_minutes,dia_seconds,precursor_ppm,product,fragment_ppm)
    hits=[]
    for item in matching:
        spec=item['scan']
        if not len(spec.mz) or not len(spec.intensity):continue
        from .rna_chromatographic_identity import diagnostic_signal
        search_ppm=max(100.,float(fragment_ppm)) if str(mode).upper()=='DIA' else float(fragment_ppm)
        intensity,observed=diagnostic_signal(spec,product,fragment_ppm,min_relative_intensity,search_ppm)
        if intensity>0:
            hits.append({'scan_id':spec.native_id,'scan_rt':float(spec.rt),
                         'observed_mz':observed,'intensity':intensity,
                         'ppm':(observed-product)/product*1e6})
    nearest_id=matching[0]['scan'].native_id if matching else None
    nearest_hits=[x for x in hits if x['scan_id']==nearest_id]
    return {'rna_diagnostic_max_intensity':max((x['intensity'] for x in hits),default=0.),
            'rna_diagnostic_trace':__import__('json').dumps(hits),
            'rna_nearest_diagnostic_peak_count':len(nearest_hits),
            'rna_diagnostic_ions':('Product [%.6f]'%product if hits else ''),
            'rna_deribosylated_mz':predicted,
            'rna_product_theoretical_mz':product,
            'rna_deribose_product_delta_da':product-predicted,
            'rna_ms2_matched_scans':len(matching),
            'rna_diagnostic_peak_count':len(hits),
            'rna_diagnostic_found':bool(hits),
            'rna_diagnostic_hits':'; '.join('%s:%.6f'%(x['scan_id'],x['observed_mz']) for x in hits)}

def annotate_rna_ms2(df,scans,library_path,method,polarity='positive',mzml_path=None):
    """RNA-specific post-extraction MS2 evidence; original MS1 columns intact."""
    import pandas as pd
    from .diagnostics import MS2Index
    scans=scans if isinstance(scans,MS2Index) else MS2Index(scans)
    from .rna_rules import expand_isomer_hypotheses
    # Preserve the zero-candidate schema before expansion; an empty result
    # must export as zero peaks rather than leave a previous GUI result behind.
    if df.empty:return df.copy()
    df=expand_isomer_hypotheses(df)
    if df.empty:
        # An empty MS1 candidate pool has no RNA identity to score. Keep the
        # normal zero-result export path instead of indexing absent MS2 columns.
        return df
    lib=load_rna_product_library(library_path)
    additions=[]
    for _,row in df.iterrows():
        entry=lib.get(str(row.code),dict(product_mz=float('nan'),product_formula=''))
        from .rna_rules import PeakScanView
        peak_scans=PeakScanView(scans,row)
        extra=match_rna_ms2(peak_scans,rna_peak_rt(row),row.theoretical_mz,int(row.charge),entry,
               mode=method.get('ms2_mode','DDA'),polarity=polarity,
               dda_minutes=float(method.get('dda_ms2_window_min',1)),
               dia_seconds=float(method.get('dia_ms2_window_sec',10)),
               precursor_ppm=float(method.get('ms2_precursor_ppm',20)),
               fragment_ppm=float(method.get('ms2_fragment_ppm',20)),
               min_relative_intensity=float(method.get('ms2_min_relative_intensity_pct',.1))/100.)
        additions.append({**entry,**extra})
    ext=pd.DataFrame(additions,index=df.index)
    for col in ext:df[col]=ext[col]
    from .rna_rules import primary_subtype,apply_ms2_score,resolve_isomers
    if 'rna_subtype' in df:df['rna_subtype']=df['rna_subtype'].map(primary_subtype)
    df['ms2_nearest_diagnostic_ions']=df.get('rna_nearest_diagnostic_peak_count',0)
    df['ms2_selected_diagnostic_peak_count']=df.get('rna_diagnostic_peak_count',0)
    if mzml_path is not None and not df.empty:
        from .near_mass_filter import filter_frame
        df=filter_frame(df,mzml_path,method)
        from .rna_nearest_identity import add_nearest_evidence as add_chromatographic_evidence
        df=add_chromatographic_evidence(df,scans,mzml_path,method,library_path)
    if 'near_mass_excluded' in df:df=df.loc[~df.near_mass_excluded.fillna(False).astype(bool)].copy()
    return resolve_isomers(apply_ms2_score(df),
        prefer_m_c=str(method.get('ms2_mode','DDA')).upper()=='DIA')


def quantify_assigned_rna(df,mzml,method):
    """Integrate only independently MS2-assigned physical peaks, once each.

    No Volume/Area is copied between candidate names. Unresolved/ambiguous or
    incompletely verified hypotheses are withheld; separate RTs stay separate.
    """
    if df.empty:return df.copy()
    if 'near_mass_excluded' in df:df=df.loc[~df.near_mass_excluded.fillna(False).astype(bool)].copy().reset_index(drop=True)
    if df.empty:return df
    from .rna_mminus1 import filter_frame
    df=filter_frame(df,mzml,method)
    if df.empty:return df
    if 'rna_assignment' not in df:raise ValueError('RNA MS2 assignment must precede quantification')
    from dataclasses import fields
    from .pipeline import Candidate,_quantify_selected_features
    names={f.name for f in fields(Candidate)}
    source_rows=df.to_dict('records')
    from .rna_rules import confirmed_rna_mask
    confirmed=confirmed_rna_mask(df).to_numpy()
    eligible_indices=[i for i,row in enumerate(source_rows)
                      if confirmed[i] and bool(row.get('rna_ms1_spectral_pass',True))
                      and bool(row.get('rna_isotope_competition_pass',True))]
    candidates=[Candidate(**{k:v for k,v in source_rows[i].items() if k in names}) for i in eligible_indices]
    # RNA isomers are resolved by real MS2 before this stage. A pre-MS2
    # Glycan charge-group representative may be an unconfirmed isomer (U/Y),
    # so it cannot suppress the independently assigned RNA's integration.
    # RNA is currently single-charge; resolve_isomers already retains one
    # representative per physical identity. Native integrators stay unchanged.
    for candidate in candidates:
        candidate.glycan_quant_group=''
        candidate.glycan_quant_owner=''
        candidate.glycan_quant_role=''
        candidate.glycan_quant_member_count=1
    lo=int(method.get('rna_charge_min',1));hi=int(method.get('rna_charge_max',3))
    full_rt=bool(method.get('full_rt',True));full_mz=bool(method.get('full_mz',True))
    # The original native Volume/Area implementation is called after assignment.
    quant_ppm=(float(method.get('ms1_mass_error_ppm',method.get('ppm',10)))
               if str(method.get('ms2_mode','DDA')).upper()=='DIA' else float(method.get('ppm',10)))
    measured=_quantify_selected_features(mzml,candidates,quant_ppm,
        charges=tuple(range(lo,hi+1)),max_isotope=int(method.get('max_isotope',8)),
        spacing_tolerance_mz=float(method.get('spacing_tolerance_mz',.0015)),
        spacing_tolerance_ppm=float(method.get('spacing_tolerance_ppm',15)),
        rt_min=None if full_rt else float(method.get('rt_min',0)),
        rt_max=None if full_rt else float(method.get('rt_max',60)),
        mz_min=None if full_mz else float(method.get('mz_min',0)),
        mz_max=None if full_mz else float(method.get('mz_max',2000))) if candidates else []
    by_id={id(c):i for c,i in zip(candidates,eligible_indices)}
    legacy_display={id(c):(float(c.quant_rt_start),float(c.quant_rt_end),float(c.quant_apex_rt)) for c in measured}
    # Identification, score, M-1 and isomer decisions above are already final.
    # Keep measured MS1 display bounds separate from MS2 quantitative bounds.
    from .rna_peak_boundaries import prepare_ms1
    repaired=prepare_ms1(mzml,[source_rows[i] for i in eligible_indices],method) if measured else []
    repair_by_id={id(c):row for c,row in zip(candidates,repaired)}
    for c in measured:
        row=repair_by_id[id(c)]
        native_apex=float(c.quant_apex_rt)
        for key,value in row.items():
            if key.startswith(('rna_display_','rna_boundary_')):setattr(c,key,value)
        if native_apex>0:c.rna_display_apex_rt=native_apex
        if str(method.get('ms2_mode','DDA')).upper()!='DIA' and 'rna_ms1_peak_area' in row:
            c.peak_area=float(row['rna_ms1_peak_area'])
            c.quant_rt_start=float(row['rna_display_rt_start']);c.quant_rt_end=float(row['rna_display_rt_end'])
    if str(method.get('ms2_mode','DDA')).upper()=='DIA' and measured:
        # Old ECCs used the native MS1 integration coordinates. Preserve those
        # display coordinates separately before MS2 overwrites quant_* fields.
        for c in measured:
            if not hasattr(c,'rna_display_rt_start'):
                c.rna_display_rt_start=float(c.quant_rt_start)
                c.rna_display_rt_end=float(c.quant_rt_end)
                c.rna_display_apex_rt=float(c.quant_apex_rt)
        from .rna_dia_quantitation import quantify_ms2
        quantify_ms2(mzml,measured,[repair_by_id[id(c)] for c in measured],method)
    elif measured:
        sums={}
        for c in measured:sums[c.code]=sums.get(c.code,0.)+max(0.,c.peak_area)
        for c in measured:c.summed_glycan_peak_area=sums[c.code]
    # Quantitative fields above remain the boundary-fix results. Only the
    # separate ECC display fields use the original mC_Priority coordinates.
    for c in measured:
        c.rna_display_rt_start,c.rna_display_rt_end,c.rna_display_apex_rt=legacy_display[id(c)]
    out=df.drop(columns=['_display_volume','_display_peak_area','_display_height'],errors='ignore').copy().reset_index(drop=True)
    for c in measured:
        i=by_id[id(c)]
        for key,value in c.__dict__.items():
            if key.startswith(('quant_','summed_glycan_','composition_area_','rna_display_','rna_boundary_')) or key in ('volume','peak_area','area','relative_abundance_pct','extraction_mode','extraction_ppm','allowed_charges','max_charge','glycan_quant_group','glycan_quant_owner','glycan_quant_role','glycan_quant_member_count'):
                if key not in out:out[key]=pd.Series([None]*len(out),dtype=object)
                out.at[i,key]=value
    from .rna_dia_quantitation import RNA_DIA_STAGE
    out['rna_quant_stage']=(RNA_DIA_STAGE if str(method.get('ms2_mode','DDA')).upper()=='DIA' else 'after_ms2_assignment')
    withheld=set(range(len(out)))-set(eligible_indices)
    for i in withheld:
        # Keep the review row and original MS1 score, but never integrate or
        # duplicate a signal whose molecular ownership is unresolved by these
        # new precursor guards. No volume is transferred to another code.
        for key in ('volume','peak_area','area','quant_height','summed_glycan_volume',
                    'summed_glycan_peak_area','relative_abundance_pct','summed_glycan_relative_pct'):
            out.at[i,key]=np.nan
        out.at[i,'rna_quant_stage']='candidate: quantification awaits independent MS2 assignment'
    return out
