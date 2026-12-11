"""GlycanExtract v1.06 final-result template and library-driven abundance export.

Glycan and RNA Final tables expose the five-component score breakdown.
"""
import csv
import re
from pathlib import Path
import numpy as np
import pandas as pd

# Legacy ordering is kept only for libraries containing exactly these five categories.
SUBTYPES=('High-mannose','Undecorated','Fucosylated','Sialylated','Sialofucosylated')
FINAL_COLUMNS=('Sample', 'Feature #', 'Glycan Code', 'Glycan Composition', 'Glycan Subtype', 'Glycan Formula', 'Neutral Mass', 'Scan Time (min)', 'Scan Start (min)', 'Scan End (min)', 'Charge State', 'Theoretical m/z', 'Observed m/z', 'Mass Error (PPM)', 'Height', 'Height (%)', 'Volume', 'Volume (%)', 'Peak Area', 'Peak Area (%)', 'MS2', 'MS2 Matched Scans', 'Glycan Diagnostic Ions', 'Neu5Ac Diagnostic Ions', 'Neu5Gc Diagnostic Ions', 'Glycan Diagnostic Ion Count', 'Glycan Score', 'Isotope Distribution Score')

RNA_FINAL_COLUMNS=('Sample', 'Feature #', 'RNA Code', 'RNA Composition', 'RNA Subtype', 'RNA Formula', 'Neutral Mass', 'Scan Time (min)', 'Scan Start (min)', 'Scan End (min)', 'Charge State', 'Theoretical m/z', 'Observed m/z', 'Mass Error (PPM)', 'Height', 'Height (%)', 'Peak Area', 'Peak Area (%)', 'MS2', 'MS2 Matched Scans', 'RNA Diagnostic Ions', 'RNA Diagnostic Ion Count', 'RNA Score', 'Isotope Distribution Score')



def normalize_sample_name(name):
    """Short stable labels for H1/H2/P1/P2 N-glycan runs; keep distinct replicates."""
    stem=Path(str(name)).stem if str(name).lower().endswith('.mzml') else str(name)
    match=re.fullmatch(r'(H1|H2|P1|P2)-Nglycan(?:-\1-Nglycan)?\s*(?:\(([12])\))?',stem.strip(),flags=re.I)
    if match:
        return match.group(1).upper()+'-Nglycan'+(' (2)' if match.group(2)=='2' else '')
    return stem

def canonical_subtype(v):
    value=str(v).strip()
    if value.lower() in ('high-mannose','high mannose','hm'):return 'High-mannose'
    return value

def normalize_diagnostic_text(value):
    """Normalize all legacy and current ion labels as NAME [m/z]."""
    from glycanextract.core.ion_labels import format_ion_list
    return format_ion_list(value)

def _library_column(row, name):
    """Read either historical sentence-case or current title-case library headings."""
    return next((str(value).strip() for key, value in row.items()
                 if key is not None and key.strip().casefold() == name.casefold()
                 and value is not None), '')


def library_subtypes(path):
    """Return all distinct Input library subtypes, preserving the supplied spelling."""
    if not path or not Path(path).is_file():
        return []
    categories = []
    with open(path, encoding='utf-8-sig', newline='') as f:
        reader = csv.DictReader(f)
        field='RNA Subtype' if reader.fieldnames and 'RNA Subtype' in reader.fieldnames else 'Glycan Subtype'
        if not reader.fieldnames or not any(h.strip().casefold() == field.casefold() for h in reader.fieldnames):
            raise ValueError('Input library is missing Glycan Subtype column.')
        for row in reader:
            name = _library_column(row, field)
            if name and name not in categories:
                categories.append(name)
    if set(categories) == set(SUBTYPES):
        return list(SUBTYPES)
    return categories


def library_lookup(path):
    from glycanextract.core.library_metadata import feature_code
    lookup={}
    if path and Path(path).is_file():
        with open(path,encoding='utf-8-sig',newline='') as f:
            for r in csv.DictReader(f):
                code=_library_column(r,'Glycan Code')
                if code:
                    key=feature_code(code)
                    if key in lookup and lookup[key]!=r:
                        raise ValueError('Duplicate normalized Glycan Code: '+key)
                    lookup[key]=r
    return lookup

def build_final_table(src,sample,library_path,ms2_status=None,ms2_detail=None,include_unquantified=False):
    """Use score-filtered raw feature rows; remove all features with non-positive height, volume, or peak area.

    Abundance is recomputed against this final export pool, separately for each sample.
    include_unquantified is for the GUI candidate table only; exports keep the default.
    """
    if 'ms2_selected_diagnostic_peak_count' not in src or src['ms2_selected_diagnostic_peak_count'].isna().any():
        raise ValueError('MS2 peak counts require re-extracting MS2 for older results; do not substitute ion type counts.')
    src=src.copy().reset_index(drop=True)
    def series(key, fallback=None, default=''):
        if key in src:return src[key]
        if fallback and fallback in src:return src[fallback]
        return pd.Series([default]*len(src),index=src.index)
    height=pd.to_numeric(series('_display_height','quant_height',0),errors='coerce').fillna(0)
    if '_display_height' not in src and 'quant_height' not in src:height=pd.to_numeric(series('height',default=0),errors='coerce').fillna(0)
    volume=pd.to_numeric(series('_display_volume','volume',0),errors='coerce').fillna(0)
    area=pd.to_numeric(series('_display_peak_area','peak_area',0),errors='coerce').fillna(0)
    additional=src.additional_request.fillna(False).astype(bool) if 'additional_request' in src else pd.Series(False,index=src.index)
    valid=pd.Series(True,index=src.index) if include_unquantified else ((height>0)&(volume>0)&(area>0))|additional
    src=src.loc[valid].reset_index(drop=True)
    height=height[valid].reset_index(drop=True); volume=volume[valid].reset_index(drop=True); area=area[valid].reset_index(drop=True)
    def pct(arr):
        total=arr.sum();return arr*100/total if total>0 else arr*0
    def val(primary,alt=None):
        return series(primary,alt).reset_index(drop=True)
    lookup=library_lookup(library_path)
    codes=val('code').astype(str).str.replace(r'\.0$','',regex=True)
    from glycanextract.core.library_metadata import feature_code
    meta=[lookup.get(feature_code(x),{}) for x in codes]
    def fld(key):
        internal={'Glycan Composition':'glycan_composition','Glycan Subtype':'glycan_subtype',
                  'Glycan Formula':'glycan_formula','Neutral Mass':'neutral_mass'}.get(key)
        values=[]
        for i,row in enumerate(meta):
            local=str(src[internal].iat[i]) if internal in src and pd.notna(src[internal].iat[i]) else ''
            values.append(_library_column(row,key) or (local if local!='0.0' else ''))
        return values
    def rtval(primary,fallback):
        a=pd.to_numeric(val(primary,fallback),errors='coerce');b=pd.to_numeric(val(fallback),errors='coerce')
        return a.where(a.notna()&(a>0),b)
    # Reintegrated features use the repaired bounds for both metrics. Other
    # features retain the native quantitation interval across their selected ions.
    from glycanextract.core.result_metrics import glycan_integration_bounds
    start, end = glycan_integration_bounds(src)
    if ms2_status:
        ms2=src.apply(lambda r:'×' if bool(r.get('additional_request',False)) and r.get('additional_status')!='Detected' else ms2_status(r),axis=1).reset_index(drop=True)
        details=[(0,0) if bool(r.get('additional_request',False)) and r.get('additional_status')!='Detected' else ms2_detail(r) for _,r in src.iterrows()]
        # Unknown MS2 evidence must never be misrepresented as a negative match.
        if not ms2.isin(['√','×']).all():
            raise ValueError('MS2 was not evaluated for all exported features. Load MS2 scans or perform MS2 matching before Final export. An untested feature cannot be marked ×.')
    else:
        raise ValueError('MS2 matching status is required for the Final template.')
    from glycanextract.core.diagnostic_filter import filter_diagnostic_text, count_selected_text
    def diag(key, family):
        values=val(key).fillna('').map(lambda text:filter_diagnostic_text(text,family))
        if family not in ('NeuAc','NeuGc'):return values
        residue='A' if family=='NeuAc' else 'G'
        for i,entry in enumerate(meta):
            composition=str(_library_column(entry,'Glycan Composition') or '')
            # Unknown library composition cannot be interpreted as a zero count.
            declared=re.search(r'(?:^|[^A-Za-z])'+residue+r'(\d+)',composition)
            has_sialic_composition=bool(re.search(r'(?:^|[^A-Za-z])[AG]\d+',composition))
            if has_sialic_composition and (not declared or int(declared.group(1))==0):
                values.iat[i]=''
        return values
    out=pd.DataFrame({
        'Sample':normalize_sample_name(sample),
        'Feature #':val('feature_id','cache_index'),
        'Glycan Code':[(_library_column(row,'Glycan Code') or code) for row,code in zip(meta,codes)],
        'Glycan Composition':fld('Glycan Composition'),
        'Glycan Subtype':fld('Glycan Subtype'),
        'Glycan Formula':fld('Glycan formula'),
        'Neutral Mass':pd.to_numeric(pd.Series(fld('Neutral mass')),errors='coerce'),
        'Scan Time (min)':rtval('quant_apex_rt','rt'),
        'Scan Start (min)':start,
        'Scan End (min)':end,
        'Charge State':val('charge'),
        'Theoretical m/z':val('theoretical_mz'),
        'Observed m/z':val('observed_mz'),
        'Mass Error (PPM)':val('ppm'),
        'Height':height,
        'Height (%)':pct(height),
        'Volume':volume,
        'Volume (%)':pct(volume),
        'Peak Area':area,
        'Peak Area (%)':pct(area),
        'MS2':ms2,
        'MS2 Matched Scans':[d[0] for d in details],
        'Glycan Diagnostic Ions':diag('glycan_diagnostic_ions','Hex'),
        'Neu5Ac Diagnostic Ions':diag('neuac_diagnostic_ions','NeuAc'),
        'Neu5Gc Diagnostic Ions':diag('neugc_diagnostic_ions','NeuGc'),
        'Glycan Diagnostic Ion Count':pd.to_numeric(val('ms2_selected_diagnostic_peak_count'),errors='raise').astype(int),
        'Glycan Score':pd.to_numeric(val('score'),errors='coerce').round(2),
        'Isotope Distribution Score':pd.to_numeric(val('isotope_pattern_score'),errors='coerce').round(2),
    })
    # Source v1.06 uses glycan_diagnostic_ion_types rather than glycan_diagnostic_ions.
    if 'glycan_diagnostic_ions' not in src.columns:
        out['Glycan Diagnostic Ions']=diag('glycan_diagnostic_ion_types','Hex')
    # Enforce exact template and numeric, two-decimal MS1 scores.
    if tuple(out.columns)!=FINAL_COLUMNS:
        raise AssertionError('Final result export schema differs from the canonical 28-column template.')
    if additional.any():
        out['Detection Status']=src['additional_status'].fillna('').to_numpy()
        out['Additional Composition']=src['additional_composition'].fillna('').to_numpy()
        out['Additional Signature']=src['additional_signature'].fillna('').to_numpy()
    return out.sort_values(['Sample','Scan Time (min)'],kind='stable').reset_index(drop=True)

def summarize_abundance(final_table, library_path=None):
    """Volume percentages for EVERY subtype in the selected Input library.

    When supplied, the library determines all categories (including undetected
    categories, exported as 0.00). The Final table determines sample names and
    measured volumes. Without a library, e.g. importing historical Final files,
    all observed subtypes are preserved, never restricted to five categories.
    """
    if 'RNA Code' in final_table:
        from .rna_abundance import rna_peak_abundance
        return rna_peak_abundance(final_table)
    tbl=final_table.copy()
    if 'RNA Subtype' in tbl:tbl=tbl.rename(columns={'RNA Subtype':'Glycan Subtype'})
    for c in ('Sample','Glycan Subtype','Height','Volume','Peak Area'):
        if c not in tbl:raise ValueError(f'Missing final result column: {c}')
    source_subtypes=library_subtypes(library_path) if library_path else []
    observed=[str(x).strip() for x in tbl['Glycan Subtype'].dropna() if str(x).strip()]
    distinct=list(dict.fromkeys(observed))
    if source_subtypes:
        # Include all library categories, even those absent in detected peaks.
        # Preserve extra observed labels when combining results from several libraries.
        categories=list(source_subtypes)+[x for x in distinct if x not in source_subtypes]
    else:
        categories=distinct
    if not categories and library_path:
        categories=source_subtypes
    v=pd.to_numeric(tbl['Volume'],errors='coerce').fillna(0)
    h=pd.to_numeric(tbl['Height'],errors='coerce').fillna(0)
    a=pd.to_numeric(tbl['Peak Area'],errors='coerce').fillna(0)
    tbl=tbl[(v>0)&(h>0)&(a>0)].copy()
    tbl['Volume']=pd.to_numeric(tbl['Volume'])
    result=pd.DataFrame({'Subtype':categories})
    for sample in dict.fromkeys(final_table['Sample'].astype(str)):
        group=tbl[tbl['Sample'].astype(str)==sample]
        total=float(group['Volume'].sum())
        sums=group.groupby('Glycan Subtype')['Volume'].sum()
        result[f'{sample} (%)']=[round(float(sums.get(k,0))/total*100,2) if total>0 else 0.0 for k in categories]
    return result


def write_final_csv(table, path):
    """One export path for Glycan/RNA Final CSV, including score formatting."""
    if tuple(table.columns[:len(FINAL_COLUMNS)])!=FINAL_COLUMNS and tuple(table.columns[:len(RNA_FINAL_COLUMNS)])!=RNA_FINAL_COLUMNS:
        raise ValueError('Final CSV must match the exact Glycan/RNA template.')
    table=table.copy()
    score_column='Glycan Score' if 'Glycan Score' in table else 'RNA Score'
    table[score_column]=pd.to_numeric(table[score_column],errors='coerce').map(
        lambda x: f'{x:.2f}' if pd.notna(x) else ''
    )
    if 'Isotope Distribution Score' in table:
        table['Isotope Distribution Score']=pd.to_numeric(
            table['Isotope Distribution Score'],errors='coerce').map(
                lambda x: f'{x:.2f}' if pd.notna(x) else ''
            )
    table.to_csv(path,index=False,encoding='utf-8-sig')

def write_abundance_csv(table, path):
    """Library-driven subtype abundance, two-decimal numeric text."""
    if 'RNA Code' in table:
        from .rna_abundance import write_rna_abundance
        return write_rna_abundance(table,path)
    if list(table.columns[:1])!=['Subtype'] or table['Subtype'].isna().any() or table['Subtype'].astype(str).duplicated().any():
        raise ValueError('Invalid abundance subtype labels.')
    output=table.copy()
    for col in output.columns[1:]:
        if not str(col).endswith(' (%)'):
            raise ValueError('Abundance sample headings must end with ` (%)`.')
        output[col]=pd.to_numeric(output[col],errors='coerce').map(
            lambda x: f'{x:.2f}' if pd.notna(x) else '0.00'
        )
    output.to_csv(path,index=False,encoding='utf-8-sig')


def build_rna_final_table(src,sample,library_path):
    """RNA Final includes MS2-scan candidates; diagnostic count may be zero."""
    from glycanextract.core.rna_rules import confirmed_rna_mask,candidate_rna_mask
    requests=src.loc[src.additional_request.fillna(False).astype(bool)].copy() if 'additional_request' in src else src.iloc[:0].copy()
    pending=requests.loc[requests.additional_status.ne('Detected')].copy() if len(requests) else requests
    if len(pending):src=src.drop(index=pending.index)
    src=src.loc[candidate_rna_mask(src)].copy()
    src=src.copy().reset_index(drop=True)
    if 'rna_ms2_matched_scans' not in src or 'rna_diagnostic_peak_count' not in src:
        raise ValueError('RNA MS2 evidence must be evaluated before Final export.')
    def value(key,alt=None,default=0):
        if key in src:return src[key]
        if alt and alt in src:return src[alt]
        return pd.Series(default,index=src.index)
    h=pd.to_numeric(value('_display_height','height'),errors='coerce').fillna(0)
    v=pd.to_numeric(value('_display_volume','volume'),errors='coerce')
    a=pd.to_numeric(value('_display_peak_area','peak_area'),errors='coerce')
    valid=h>0;src=src.loc[valid].reset_index(drop=True)
    h=h[valid].reset_index(drop=True);v=v[valid].reset_index(drop=True);a=a[valid].reset_index(drop=True)
    from glycanextract.core.rna_feature_identity import consolidate_rna_quant_features
    kept=consolidate_rna_quant_features(src).index
    src=src.loc[kept].reset_index(drop=True)
    h=h.loc[kept].reset_index(drop=True);v=v.loc[kept].reset_index(drop=True);a=a.loc[kept].reset_index(drop=True)
    assigned=confirmed_rna_mask(src)&v.gt(0)&a.gt(0)
    v=v.where(assigned);a=a.where(assigned)
    def pct(x):return x*100/x.sum() if x.sum()>0 else x*0
    with open(library_path,encoding='utf-8-sig',newline='') as f:lookup={r['RNA Code']:r for r in csv.DictReader(f)}
    codes=value('code',default='').astype(str);meta=[lookup.get(c,{}) for c in codes]
    def field(k):
        fallback={'RNA Composition':'rna_composition','RNA Subtype':'rna_subtype',
                  'RNA Formula':'rna_formula','Neutral Mass':'neutral_mass'}.get(k)
        return [r.get(k,'') or (str(src[fallback].iat[i]) if fallback in src and pd.notna(src[fallback].iat[i]) else '')
                for i,r in enumerate(meta)]
    def rt(k,alt):
        x=pd.to_numeric(value(k,alt),errors='coerce');y=pd.to_numeric(value(alt),errors='coerce')
        return x.where(x.notna()&(x>0),y)
    from glycanextract.core.rna_rules import primary_subtype,display_code
    display_codes=src.apply(display_code,axis=1) if len(src) else codes
    subtype=[primary_subtype(x) for x in value('rna_subtype',default='')] if 'rna_subtype' in src else [primary_subtype(x) for x in field('RNA Subtype')]
    count=pd.to_numeric(value('rna_ms2_matched_scans'),errors='raise').astype(int)
    # One RNA row has exactly one library target, including ambiguous rows.
    # Alternative candidates' evidence must never be pooled into this column.
    labels=[];target_counts=[]
    for _,row in src.iterrows():
        target=lookup.get(str(row['code']),{}).get('Product m/z')
        found=int(row.get('rna_diagnostic_peak_count',0))>0 and target is not None and str(target).strip()!=''
        labels.append('Product [%.6f]'%float(target) if found else '')
        target_counts.append(int(found))
    diagnostic=pd.Series(target_counts,index=src.index,dtype=int)
    diagnostic_labels=pd.Series(labels,index=src.index,dtype=str)
    reasons=value('rna_identity_rejection_reason',default='MS2 scan matched; independent RNA assignment incomplete').astype(str).copy()
    if 'rna_assignment' in src:
        reasons.loc[src.rna_assignment.eq('Ambiguous')]='MS2 scan matched; diagnostic evidence does not distinguish the possible RNA codes'
    reasons.loc[confirmed_rna_mask(src)&~assigned]='MS1/MS2 identity passes; native quantitative peak unavailable'
    table=pd.DataFrame({'Sample':normalize_sample_name(sample),'Feature #':value('feature_id','cache_index'),
      'RNA Code':display_codes,'RNA Composition':field('RNA Composition'),'RNA Subtype':subtype,
      'RNA Formula':field('RNA Formula'),'Neutral Mass':pd.to_numeric(pd.Series(field('Neutral Mass')),errors='raise'),
      'Scan Time (min)':rt('quant_apex_rt','rt'),'Scan Start (min)':rt('quant_rt_start','peak_start_rt'),
      'Scan End (min)':rt('quant_rt_end','peak_end_rt'),'Charge State':value('charge'),
      'Theoretical m/z':value('theoretical_mz'),'Observed m/z':value('observed_mz'),'Mass Error (PPM)':value('ppm'),
      'Height':h,'Height (%)':pct(h),'Peak Area':a,'Peak Area (%)':pct(a),
      'MS2':count.map(lambda x:'√' if x>0 else '×'),'MS2 Matched Scans':count,
      'RNA Diagnostic Ions':diagnostic_labels,'RNA Diagnostic Ion Count':diagnostic,
      'RNA Score':pd.to_numeric(value('score'),errors='raise').round(2),
      'Isotope Distribution Score':pd.to_numeric(value('isotope_pattern_score',default=np.nan),errors='coerce').round(2)})
    assert tuple(table.columns)==RNA_FINAL_COLUMNS
    if len(requests):
        table['Detection Status']=src.get('additional_status',pd.Series('',index=src.index)).fillna('').to_numpy()
        table['Additional Composition']=src.get('additional_composition',pd.Series('',index=src.index)).fillna('').to_numpy()
        table['Additional Signature']=src.get('additional_signature',pd.Series('',index=src.index)).fillna('').to_numpy()
        for _,item in pending.iterrows():
            blank={key:np.nan for key in RNA_FINAL_COLUMNS}
            blank.update(Sample=normalize_sample_name(sample),**{'Feature #':item.get('feature_id'),
                'RNA Code':item.get('code'),'RNA Composition':item.get('additional_composition'),
                'RNA Formula':item.get('rna_formula',item.get('glycan_formula')),
                'Neutral Mass':item.get('neutral_mass'),'Height':0.,'Height (%)':0.,
                'Peak Area':0.,'Peak Area (%)':0.,
                'MS2':'×','MS2 Matched Scans':0,'RNA Diagnostic Ions':'',
                'RNA Diagnostic Ion Count':0,'RNA Score':0.})
            blank.update({'Detection Status':item.get('additional_status'),
                          'Additional Composition':item.get('additional_composition'),
                          'Additional Signature':item.get('additional_signature')})
            table.loc[len(table)]=blank
    return table.sort_values(['Sample','Scan Time (min)'],kind='stable').reset_index(drop=True)
