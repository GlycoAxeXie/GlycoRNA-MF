"""Turn Additional editor requests into real MS1 library targets and audit statuses."""
import csv
import json
import math
import re
from pathlib import Path
from .composition_formula import glycan_annotation,ATOMIC_MASS


def _formula_mass(formula):
    atoms=list(re.finditer(r'([A-Z][a-z]?)(\d*)',str(formula)))
    if not atoms or ''.join(a.group(0) for a in atoms)!=formula:
        raise ValueError('Additional Formula must be an elemental formula')
    masses=dict(ATOMIC_MASS,P=30.97376199842,S=31.9720711744,D=2.01410177812)
    try:return sum(masses[a.group(1)]*int(a.group(2) or 1) for a in atoms)
    except KeyError:raise ValueError('Additional Formula contains an unsupported element') from None


def parse_additional(text,mode='Glycan'):
    if not str(text).strip():return None
    try:record=json.loads(text)
    except (TypeError,ValueError):raise ValueError('Additional must be a JSON object with Composition and Signature') from None
    if not isinstance(record,dict):raise ValueError('Additional must be a JSON object')
    comp=str(record.get('Composition','')).strip()
    raw=str(record.get('Signature','')).strip()
    if not comp or not raw:raise ValueError('Additional needs Composition and Signature')
    try:signatures=[float(x.strip()) for x in raw.split(';')]
    except ValueError:raise ValueError('Additional Signature requires positive m/z values separated by semicolons') from None
    if not all(math.isfinite(x) and x>0 for x in signatures):raise ValueError('Invalid Additional Signature m/z')
    formula=str(record.get('Formula','')).strip()
    try:mass=float(record.get('Neutral Mass') or (_formula_mass(formula) if formula else 0.))
    except (TypeError,ValueError):mass=0.
    if mode=='Glycan' and (not mass or not formula):
        match=re.fullmatch(r'H(\d+)N(\d+)F(\d+)A(\d+)(?:G(\d+))?(?:X(\d+))?',comp)
        name='_'.join(match.group(i) for i in range(1,5)) if match else comp
        if match and match.group(5):name+=f'_G{match.group(5)}'
        if match and match.group(6):name+=f'_X{match.group(6)}'
        annotation=glycan_annotation(name)
        if annotation:
            formula=formula or annotation[3]
            mass=mass or annotation[4]
    if not math.isfinite(mass) or mass<=0 or not formula:
        raise ValueError('Additional requires resolvable Neutral Mass and Formula; RNA requests must supply them for novel compounds')
    return dict(composition=comp,signature=signatures,formula=formula,mass=mass)


def expand_library(path,out,mode='Glycan'):
    """Write a working copy; original Input and built-in libraries remain unchanged."""
    from .library_editor import columns
    with open(path,encoding='utf-8-sig',newline='') as handle:
        reader=csv.DictReader(handle);fields=list(reader.fieldnames or ());rows=list(reader)
    if 'Additional' not in fields:return str(path),[]
    targets=[];existing={str(row.get(fields[0],'')).replace('_','') for row in rows}
    for i,row in enumerate(list(rows),1):
        extra=parse_additional(row.get('Additional',''),mode)
        if extra is None:continue
        code='ADD'+str(i)+'_'+re.sub(r'[^A-Za-z0-9]','',extra['composition'])
        if code.replace('_','') in existing:raise ValueError('Additional Code collision: '+code)
        existing.add(code.replace('_',''))
        if mode=='RNA':
            fresh=dict(zip(columns(mode),[code,extra['composition'],'Additional',extra['formula'],
                                           f"{extra['mass']:.9f}",extra['formula'],str(extra['signature'][0]),'']))
        else:
            fresh=dict(zip(columns(mode),[code,extra['composition'],'Additional',extra['formula'],
                                           f"{extra['mass']:.9f}",'']))
        rows.append(fresh)
        targets.append(dict(code=code.replace('_',''),source_code=row.get(fields[0],''),**extra))
    if not targets:return str(path),[]
    output=Path(out);output.parent.mkdir(parents=True,exist_ok=True)
    with output.open('w',encoding='utf-8-sig',newline='') as handle:
        writer=csv.DictWriter(handle,fieldnames=fields);writer.writeheader();writer.writerows(rows)
    return str(output),targets


def signature_pass(scans,rt,mz,targets,method):
    """Same associated scan, existing MS2 ppm and relative-intensity settings."""
    from .diagnostics import MS2Index
    index=scans if isinstance(scans,MS2Index) else MS2Index(scans)
    mode=str(method.get('ms2_mode','DDA')).upper()
    ppm=float(method.get('ms2_precursor_ppm',20))
    window=float(method.get('dda_ms2_window_min',1))
    span=float(method.get('dia_ms2_window_sec',10))/60.
    candidates=index.for_feature(rt,mz,mode,span if mode=='DIA' else window,ppm)
    for scan in candidates:
        if abs(scan.rt-rt)>(span if mode=='DIA' else window):continue
        if mode=='DIA' and not (scan.isolation_lower is not None and scan.isolation_upper is not None
                               and scan.isolation_lower<=mz<=scan.isolation_upper):continue
        if len(scan.intensity)==0:continue
        maximum=float(max(scan.intensity))
        threshold=maximum*.001
        for target in targets:
            tol=target*float(method.get('ms2_fragment_ppm',20))*1e-6
            if any(abs(m-target)<=tol and intensity>threshold for m,intensity in zip(scan.mz,scan.intensity)):
                return True
    return False


def finalize_requests(df, requests, scans, method, output_dir, source_file, mode='Glycan'):
    """Retain every requested Composition, including absent and failed targets."""
    if not requests:return df
    import pandas as pd
    import numpy as np
    output=Path(output_dir)
    df=df.copy();df['additional_request']=False;df['additional_status']=''
    df['additional_composition']='';df['additional_signature']=''
    placeholders=[];summary=[]
    for request in requests:
        code=request['code']
        indices=df.index[df['code'].astype(str).eq(code)].tolist() if 'code' in df else []
        statuses=[]
        for i in indices:
            row=df.loc[i];rt=float(row.get('quant_apex_rt',row['rt']) or row['rt'])
            if not np.isfinite(rt) or rt<=0:rt=float(row['rt'])
            passed=signature_pass(scans,rt,float(row['theoretical_mz']),request['signature'],method)
            state='Detected' if passed else 'Signature Failed'
            df.at[i,'additional_request']=True;df.at[i,'additional_status']=state
            df.at[i,'additional_composition']=request['composition']
            df.at[i,'additional_signature']=';'.join(str(x) for x in request['signature'])
            if state!='Detected':
                for field in ('volume','peak_area','area','quant_height'):
                    if field in df:df.at[i,field]=0.
            statuses.append(state)
        if not indices:
            state='Not Detected'
            new={name:np.nan for name in df.columns}
            new.update(code=code,library_name=code,description='Additional request',rt=0.,charge=1,
                theoretical_mz=(float(request['mass'])+1.007276466621),height=0.,quant_height=0.,
                volume=0.,peak_area=0.,area=0.,score=0.,snr=0.,ms2_matched_scans=0,
                ms2_selected_diagnostic_peak_count=0,rna_ms2_matched_scans=0,
                rna_diagnostic_peak_count=0,ms2_evidence_loaded=True,
                additional_request=True,additional_status=state,
                additional_composition=request['composition'],
                additional_signature=';'.join(str(x) for x in request['signature']),
                acceptance_status=state,source_file=Path(source_file).name,
                glycan_composition=request['composition'],glycan_formula=request['formula'],
                rna_composition=request['composition'],rna_formula=request['formula'],
                neutral_mass=float(request['mass']),instrument_mode=mode)
            def next_id(key):
                maximum=pd.to_numeric(df.get(key,pd.Series(dtype=float)),errors='coerce').max()
                return (int(maximum) if pd.notna(maximum) else 0)+1+len(placeholders)
            new['feature_id']=next_id('feature_id')
            new['cache_index']=next_id('cache_index')
            placeholders.append(new);statuses.append(state)
        summary.append(dict(Code=code,Composition=request['composition'],
                            Signature=';'.join(str(x) for x in request['signature']),
                            **{'Neutral Mass':request['mass'],'Detected Peaks':len(indices),
                               'Status':';'.join(sorted(set(statuses)))}))
    if placeholders:
        rows=pd.DataFrame(placeholders)
        df=rows.reindex(columns=df.columns.union(rows.columns,sort=False)) if df.empty else pd.concat([df,rows],ignore_index=True)
    pd.DataFrame(summary).to_csv(output/'Additional_Requests.csv',index=False,encoding='utf-8-sig')
    return df
