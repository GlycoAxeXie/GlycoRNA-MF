"""Indexed MS2 evidence, diagnostic identities and NeuAc/NeuGc separation."""
from bisect import bisect_left,bisect_right
import csv
import re
import numpy as np
from .ms2 import match_feature
from .ion_labels import format_ion
from .diagnostic_filter import filter_fragments, count_selected_fragments, count_matched_peaks

class MS2Index(list):
    def __init__(self, scans):
        super().__init__(scans)
        self.timed=sorted(scans,key=lambda s:s.rt);self.times=[s.rt for s in self.timed]
        self.precursors=sorted((s for s in scans if s.precursor_mz is not None),key=lambda s:s.precursor_mz)
        self.masses=[s.precursor_mz for s in self.precursors]
    def for_feature(self,rt,mz,mode,window,ppm):
        if mode=='DDA':
            tol=mz*ppm*1e-6
            return self.precursors[bisect_left(self.masses,np.nextafter(mz-tol,-np.inf)):bisect_right(self.masses,np.nextafter(mz+tol,np.inf))]
        return self.timed[bisect_left(self.times,np.nextafter(rt-window,-np.inf)):bisect_right(self.times,np.nextafter(rt+window,np.inf))]

def ion_family(name):
    return 'NeuGc' if 'NeuGc' in name else 'NeuAc' if 'NeuAc' in name else 'Glycan'

def composition_counts(text):
    """Read explicit residue counts; an unknown notation is never treated as zero."""
    value=re.sub(r'\s+','',str(text or ''))
    # A derivatization suffix such as '+H+D' changes the molecular formula,
    # not the Hex/HexNAc/Fuc/NeuAc/NeuGc residue counts.
    matched=re.fullmatch(r'((?:[HNFAG]\d+)+)(?:\+[HD])*',value)
    if matched:value=matched.group(1)
    tokens=re.findall(r'(H|N|F|A|G)(\d+)',value)
    if not tokens or ''.join(k+n for k,n in tokens)!=value or not {'H','N'}<=set(k for k,_ in tokens):return None
    if len(set(k for k,_ in tokens))!=len(tokens):return None
    result={k:0 for k in ('H','N','F','A','G')}
    result.update({k:int(n) for k,n in tokens})
    return result

def library_compositions(path):
    if not path:return {}
    try:
        with open(path,encoding='utf-8-sig',newline='') as stream:
            rows=csv.DictReader(stream)
            fields={re.sub(r'[^a-z0-9]','',name.lower()):name for name in (rows.fieldnames or [])}
            code_key=fields.get('glycancode');composition_key=fields.get('glycancomposition')
            if not code_key or not composition_key:return {}
            result={}
            for row in rows:
                code=str(row.get(code_key,'')).strip().replace('_','')
                counts=composition_counts(row.get(composition_key,''))
                if code in result and result[code]!=counts:result[code]=None
                else:result[code]=counts
            return result
    except (OSError,csv.Error):return {}

def library_sialic_compositions(path):
    """Map a library code to its declared A/G residues; unknown is not absence."""
    return {code:(counts['A'],counts['G']) if counts is not None else None
            for code,counts in library_compositions(path).items()}

def _allowed_fragments(fragments,identity):
    if identity is None:return fragments
    if isinstance(identity,dict):
        required={
            'HexNAc 138':('N',), 'HexNAc 144':('N',), 'HexNAc-2H2O':('N',),
            'Hex':('H',), 'HexNAc-H2O':('N',), 'HexNAc 204':('N',),
            'Hex-HexNAc':('H','N'), 'NeuAc-H2O':('A',), 'NeuAc':('A',),
            'Hex2-HexNAc':('H','H','N'), 'Fuc-HexNAc':('F','N'),
            'HexNAc2':('N','N'), 'NeuGc':('G',), 'NeuGc-H2O':('G',),
            'Hex-HexNAc-NeuAc':('H','N','A')}
        from collections import Counter
        return [f for f in fragments if all(identity.get(k,0)>=v for k,v in Counter(required.get(f['name'],())).items())]
    a,g=identity
    return [f for f in fragments if (a or ion_family(f['name'])!='NeuAc') and (g or ion_family(f['name'])!='NeuGc')]

def diagnostic_summary(matches,identity=None):
    # DDA: union of matched scans; DIA: one scan selected by the locked-window forward rule.
    unique={f['name']:float(f['theoretical_mz']) for m in matches for f in _allowed_fragments(m['fragments'],identity)}
    names=sorted(unique,key=lambda n:(unique[n],n))
    selected=[{'name':n,'theoretical_mz':unique[n]} for n in names]
    hex_ions=filter_fragments(selected,'Hex')
    neuac_ions=filter_fragments(selected,'NeuAc')
    neugc_ions=filter_fragments(selected,'NeuGc')
    return {'glycan_diagnostic_ion_types':hex_ions, 'neuac_diagnostic_ions':neuac_ions, 'neugc_diagnostic_ions':neugc_ions, 'ms2_diagnostic_types_count':count_selected_fragments(selected)}

def sialic_evidence(matches,identity):
    """Report composition-compatible MS2 evidence without changing candidate calls."""
    if identity is None:return 'Composition not resolved'
    ac,gc=identity['A'],identity['G']
    if not ac and not gc:return 'No sialic acid in Input composition'
    # Opposing oxonium signals in the same isolation can indicate coisolation;
    # inspect them before filtering display labels to the declared composition.
    per_scan=[{ion_family(f['name']) for f in m['fragments']} for m in matches]
    ac_seen=any('NeuAc' in f for f in per_scan)
    gc_seen=any('NeuGc' in f for f in per_scan)
    if ac and gc:
        return ('Neu5Ac and Neu5Gc MS2 supported' if any({'NeuAc','NeuGc'}<=f for f in per_scan)
                else 'Mixed composition; incomplete same-scan MS2 evidence')
    if ac and ac_seen and not gc_seen:return 'Neu5Ac MS2 supported'
    if gc and gc_seen and not ac_seen:return 'Neu5Gc MS2 supported'
    if ac_seen or gc_seen:return 'Conflicting or coisolated Neu5Ac/Neu5Gc ions; unresolved'
    return 'MS1 formula only; sialic MS2 not observed'

def annotate_features(df,scans,method,progress=None,display_cache=None,library_path=None):
    indexed=scans if hasattr(scans,'for_feature') else MS2Index(scans)
    compositions=library_compositions(library_path)
    records=[]
    for i,(_,r) in enumerate(df.iterrows()):
        apex=float(r.get('quant_apex_rt',r.rt))
        if not np.isfinite(apex) or apex<=0:apex=float(r.rt)
        match_rt=apex if str(method.get('ms2_mode','DDA')).upper()=='DIA' else float(r.rt)
        matches=match_feature(indexed,match_rt,float(r.observed_mz),mode=method.get('ms2_mode','DDA'),dda_minutes=float(method.get('dda_ms2_window_min',1)),dia_seconds=float(method.get('dia_ms2_window_sec',10)),precursor_ppm=float(method.get('ms2_precursor_ppm',20)),fragment_ppm=float(method.get('ms2_fragment_ppm',20)),min_relative_intensity=float(method.get('ms2_min_relative_intensity_pct',.1))/100.)
        identity=compositions.get(str(r.code).replace('_',''))
        if identity is None:
            identity=composition_counts(r.get('glycan_composition',''))
        raw=diagnostic_summary(matches)
        assigned=[dict(m,fragments=_allowed_fragments(m['fragments'],identity)) for m in matches]
        if display_cache is not None:
            key=(round(float(r.rt),5),round(float(r.observed_mz),5),str(r.code),int(r.charge))
            display_cache[key]=assigned
        info=diagnostic_summary(assigned)
        info['sialic_evidence']=sialic_evidence(matches,identity)
        info['ms2_raw_neuac_diagnostic_ions']=raw['neuac_diagnostic_ions']
        info['ms2_raw_neugc_diagnostic_ions']=raw['neugc_diagnostic_ions']
        info['ms2_unassigned_sialic_reason']='; '.join(
            f'{family} m/z-window signal not assigned: library composition has no {residue}'
            for family,residue,value,amount in [('NeuAc','A',raw['neuac_diagnostic_ions'],identity['A'] if identity else None),('NeuGc','G',raw['neugc_diagnostic_ions'],identity['G'] if identity else None)]
            if value and amount==0)
        nearest_selected=count_selected_fragments(assigned[0]['fragments']) if assigned else 0
        # Count only the same scan's validated, composition-compatible ions.
        allowed={float(f['theoretical_mz']) for f in assigned[0]['fragments']} if assigned else set()
        info['ms2_selected_diagnostic_peak_count']=count_matched_peaks(matches[0]['scan'],float(method.get('ms2_fragment_ppm',20)),float(method.get('ms2_min_relative_intensity_pct',.1))/100.,allowed) if matches else 0
        info.update(ms2_matched_scans=len(matches),ms2_nearest_diagnostic_ions=nearest_selected if str(method.get('ms2_mode','DDA')).upper()=='DIA' else len(assigned[0]['fragments']) if assigned else 0,ms2_evidence_loaded=True)
        records.append(info)
        if progress and i%2000==0:progress(f'MS2 诊断离子：{i+1:,}/{len(df):,}')
    import pandas as pd
    extra=pd.DataFrame(records,index=df.index)
    for key in extra:df[key]=extra[key]
    return df
