"""GlycoRNA-only, source-traceable MS1/MS2 ownership and confirmation.

No changes to peak detection, isotope scoring, competition, or integration.
An isolation window is a coverage condition, not unique precursor identity.
"""
import json
import math
import re
from pathlib import Path
from collections import defaultdict
import numpy as np
import pandas as pd


def diagnostic_hits(scan,targets,ppm):
    if scan is None or not len(scan.intensity):return []
    key=(tuple((str(name),float(mass)) for name,mass in targets),float(ppm))
    cache=getattr(scan,'_glyconuc_diagnostic_cache',{})
    if key in cache:return cache[key]
    from .rna_isotope_identity import spectral_peak,window_sum
    from .rna_weighted_mass import _component
    mz=np.asarray(scan.mz);y=np.asarray(scan.intensity)
    bp=int(np.argmax(y));base=float(y[bp])
    if scan.is_profile:base=window_sum(mz,y,float(mz[bp]),ppm)
    if base<=0:return []
    found={}
    for name,target in targets:
        target=float(target)
        if scan.is_profile:
            peak=spectral_peak(mz,y,target,ppm,True)
            ids=[int(np.argmin(abs(mz-peak['mz'])))] if peak['present'] else []
        else:ids=np.flatnonzero((abs(mz-target)<=target*ppm*1e-6)&(y>0))
        for j in ids:
            component=_component(scan,int(j))
            error=(component['mz']/target-1)*1e6
            fraction=component['signal']/base
            if abs(error)>ppm or fraction<.001:continue
            hit=dict(name=str(name),theoretical_mz=target,observed_mz=component['mz'],
                     intensity=component['signal'],relative_intensity=fraction,
                     mass_error_ppm=error,source_index=int(j))
            if j not in found:found[int(j)]=hit
            else:
                previous=found[int(j)]
                labels=list(dict.fromkeys(previous['name'].split(' / ')+[str(name)]))
                if abs(error)<abs(previous['mass_error_ppm']):found[int(j)]=hit
                found[int(j)]['name']=' / '.join(labels)
    result=[found[k] for k in sorted(found)]
    cache[key]=result;scan._glyconuc_diagnostic_cache=cache
    return result


def joint_hits(scan,targets,ppm):
    from .glyco_nucleoside import _weighted_ppm
    rh=diagnostic_hits(scan,targets[0],ppm);gh=diagnostic_hits(scan,targets[1],ppm)
    # One measured centroid is not two independent diagnostic categories.
    shared={x['source_index'] for x in rh}&{x['source_index'] for x in gh}
    rh=[x for x in rh if x['source_index'] not in shared]
    gh=[x for x in gh if x['source_index'] not in shared]
    rp=_weighted_ppm(rh);gp=_weighted_ppm(gh)
    passed=bool(rh and gh and rp is not None and gp is not None and abs(rp)<=ppm and abs(gp)<=ppm)
    return dict(rna=rh,glycan=gh,rna_ppm=rp,glycan_ppm=gp,passed=passed,
                shared_category_centroids=sorted(shared))


def feature_bounds(feature):
    try:a=float(feature.peak_start_rt);b=float(feature.peak_end_rt)
    except (AttributeError,TypeError,ValueError):return None
    return (a,b) if math.isfinite(a) and math.isfinite(b) and a<=float(feature.rt)<=b and a<b else None


def experiment(scan):
    m=re.search(r'(?:^|\s)experiment=([^\s]+)',str(scan.native_id))
    return m.group(1) if m else ''


def covers(scan,feature,method):
    bounds=feature_bounds(feature)
    if bounds is None or not bounds[0]<=float(scan.rt)<=bounds[1]:return False
    mode=str(method.get('ms2_mode','DDA')).upper()
    limit=float(method.get('dia_ms2_window_sec',10))/60 if mode=='DIA' else float(method.get('dda_ms2_window_min',1))
    if abs(float(scan.rt)-float(feature.rt))>limit+1e-12:return False
    theory=float(feature.theoretical_mz);observed=float(feature.observed_mz)
    if scan.selected_charge not in (None,int(feature.charge)):return False
    if scan.isolation_lower is not None and scan.isolation_upper is not None:
        if not (scan.isolation_lower<=theory<=scan.isolation_upper and
                scan.isolation_lower<=observed<=scan.isolation_upper):return False
    else:return False
    if mode=='DDA':
        if scan.precursor_mz is None:return False
        if abs(scan.precursor_mz-observed)>observed*float(method.get('ms2_precursor_ppm',20))*1e-6:return False
    return True


def local_scans(scans,feature,method):
    bounds=feature_bounds(feature)
    if bounds is None:return []
    a,b=bounds;mode=str(method.get('ms2_mode','DDA')).upper()
    limit=float(method.get('dia_ms2_window_sec',10))/60 if mode=='DIA' else float(method.get('dda_ms2_window_min',1))
    a=max(a,float(feature.rt)-limit);b=min(b,float(feature.rt)+limit)
    mass=float(feature.theoretical_mz);observed=float(feature.observed_mz);charge=int(feature.charge)
    tolerance=observed*float(method.get('ms2_precursor_ppm',20))*1e-6
    pool=scans.for_feature((a+b)/2,observed,mode,(b-a)/2,
                          float(method.get('ms2_precursor_ppm',20))) if hasattr(scans,'for_feature') else scans
    selected=[]
    for s in pool:
        if not a<=s.rt<=b or s.selected_charge not in (None,charge):continue
        if s.isolation_lower is not None and s.isolation_upper is not None:
            if not (s.isolation_lower<=mass<=s.isolation_upper and s.isolation_lower<=observed<=s.isolation_upper):continue
        else:continue
        if mode=='DDA' and (s.precursor_mz is None or abs(s.precursor_mz-observed)>tolerance):continue
        selected.append(s)
    return sorted(selected,key=lambda s:(s.rt,s.native_id))


def local_selector(scans,rt,mz,charge,method,targets):
    # Old results without local bounds are not allowed a one-minute fallback.
    seconds=float(method.get('dia_ms2_window_sec',10))
    f=pd.Series(dict(rt=rt,observed_mz=mz,theoretical_mz=mz,charge=charge,
                     peak_start_rt=rt-seconds/60,peak_end_rt=rt+seconds/60))
    ppm=float(method.get('ms2_fragment_ppm',20))
    choices=[s for s in local_scans(scans,f,method) if joint_hits(s,targets,ppm)['passed']]
    return min(choices,key=lambda s:(abs(s.rt-rt),s.rt,s.native_id)) if choices else None


def ms1_support(feature,scan,ms1,ms1_ids,ppm,times,cache=None):
    bounds=feature_bounds(feature);mass=float(feature.theoretical_mz)
    if bounds is None:return None
    start=int(np.searchsorted(times,bounds[0],'left'));end=int(np.searchsorted(times,bounds[1],'right'))
    key=(mass,start,end,ppm)
    cached=cache.get(key) if cache is not None else None
    if cached is None:
        choices=[]
        for i in range(start,end):
            rt,mz,y=ms1[i]
            a=np.searchsorted(mz,mass*(1-ppm*1e-6),'left');b=np.searchsorted(mz,mass*(1+ppm*1e-6),'right')
            ids=[j for j in range(int(a),int(b)) if y[j]>0]
            if ids:
                j=min(ids,key=lambda j:(-float(y[j]),j));choices.append((float(rt),-float(y[j]),i,j))
        cached=(np.asarray([x[0] for x in choices]),choices)
        if cache is not None:cache[key]=cached
    trace_times,choices=cached
    if not choices:return None
    pos=int(np.searchsorted(trace_times,scan.rt))
    near=[choices[k] for k in (pos-1,pos) if 0<=k<len(choices)]
    _,_,i,j=min(near,key=lambda x:(abs(x[0]-scan.rt),*x[1:]));rt,mz,y=ms1[i]
    return dict(scan_id=str(ms1_ids[i]) if ms1_ids else f'ms1_index={i}',rt=float(rt),
                source_index=int(j),mz=float(mz[j]),intensity=float(y[j]),
                error_ppm=(float(mz[j])/mass-1)*1e6,rt_gap_seconds=abs(rt-scan.rt)*60)


def _key(feature):return (str(feature.code),int(feature.charge),float(feature.rt),float(feature.theoretical_mz))


def assign_features(df,scans,rows,method,rna_library_path=None,display_cache=None,ms1=None,ms1_ids=None):
    from .diagnostics import MS2Index
    from .glyco_nucleoside import _targets,default_signatures
    indexed=scans if hasattr(scans,'for_feature') else MS2Index(scans)
    entries={x['name']:x for x in rows};defaults=default_signatures(rna_library_path)
    ppm=float(method.get('ms2_fragment_ppm',20));mppm=float(method.get('ms1_mass_error_ppm',10))
    ms1=[] if ms1 is None else ms1;times=np.asarray([x[0] for x in ms1])
    options=defaultdict(list);claims=defaultdict(list);reasons={};audit=[];conflicts=[];source_cache={}
    for pos,(_,f) in enumerate(df.iterrows()):
        reasons[pos]='no same-scan dual diagnostic evidence inside the MS1 detection lobe'
        if feature_bounds(f) is None:reasons[pos]='invalid or absent MS1 local peak boundaries';continue
        if str(f.get('glycan_quant_role',''))=='charge_member':reasons[pos]='native deduplication charge member';continue
        if abs(float(f.observed_mz)/float(f.theoretical_mz)-1)*1e6>mppm:
            reasons[pos]='MS1 precursor mass exceeds configured tolerance';continue
        if not len(ms1):reasons[pos]='raw MS1 source evidence unavailable';continue
        targets=_targets(entries[str(f.code)],*defaults)
        for scan in local_scans(indexed,f,method):
            hit=joint_hits(scan,targets,ppm)
            source=ms1_support(f,scan,ms1,ms1_ids,mppm,times,source_cache) if hit['passed'] else None
            item=dict(feature_id=int(f.feature_id),code=str(f.code),ms1_rt=float(f.rt),
                      scan_id=str(scan.native_id),ms2_rt=float(scan.rt),experiment_id=experiment(scan),
                      precursor_mz=scan.precursor_mz,isolation_lower=scan.isolation_lower,
                      isolation_upper=scan.isolation_upper,ms1=source,
                      rt_limit_seconds=float(method.get('dia_ms2_window_sec',10)) if str(method.get('ms2_mode','DDA')).upper()=='DIA' else float(method.get('dda_ms2_window_min',1))*60,**hit)
            audit.append(item)
            if not hit['passed'] or source is None:continue
            option=dict(pos=pos,feature=f,scan=scan,proof=item,owned=True)
            options[pos].append(option);claims[scan.native_id].append(option)
    # Same physical precursor/lobe representations compete for local ownership.
    # Different independent precursors may share a spectrum only with exclusive
    # diagnostic-centroid support for every retained precursor.
    for sid,items in claims.items():
        groups=defaultdict(list)
        for op in items:groups[(str(op['feature'].code),int(op['feature'].charge),float(op['feature'].theoretical_mz))].append(op)
        for group in groups.values():
            if len(group)<2:continue
            ranked=sorted(group,key=lambda op:abs(op['scan'].rt-float(op['feature'].rt)))
            best=abs(ranked[0]['scan'].rt-float(ranked[0]['feature'].rt))
            tie=abs(abs(ranked[1]['scan'].rt-float(ranked[1]['feature'].rt))-best)<1e-12
            for op in ranked[0 if tie else 1:]:
                op['owned']=False;reasons[op['pos']]='duplicate MS1-lobe claim on the same MS2 scan'
                conflicts.append(dict(scan_id=sid,feature_id=int(op['feature'].feature_id),reason=reasons[op['pos']]))
        alive=[op for op in items if op['owned']]
        if len(alive)>1:
            sources=[(op['proof']['ms1']['scan_id'],op['proof']['ms1']['source_index']) for op in alive]
            independent=(len(set(sources))==len(sources) and len({x[0] for x in sources})==1)
            signatures=[{(family,h['source_index']) for family in ('rna','glycan') for h in op['proof'][family]} for op in alive]
            exclusive=[bool(signatures[i]-set().union(*(signatures[j] for j in range(len(alive)) if j!=i))) for i in range(len(alive))]
            if not independent or not all(exclusive):
                for op in alive:
                    op['owned']=False;reasons[op['pos']]='coisolated MS2 lacks independent precursor and exclusive diagnostic evidence'
                    conflicts.append(dict(scan_id=sid,feature_id=int(op['feature'].feature_id),reason=reasons[op['pos']]))
    records=[]
    for pos,(_,f) in enumerate(df.iterrows()):
        available=[op for op in options[pos] if op['owned']]
        op=min(available,key=lambda op:(abs(op['scan'].rt-float(f.rt)),op['scan'].rt,op['scan'].native_id)) if available else None
        hit=op['proof'] if op else None;scan=op['scan'] if op else None
        rec=dict(instrument_mode='Glyco-nucleoside',glyconuc_confirmation='Confirmed' if op else 'Not confirmed',
                 glyconuc_rna_hits='; '.join(f"{x['name']} [{x['observed_mz']:.6f}]" for x in hit['rna']) if hit else '',
                 glyconuc_glycan_hits='; '.join(f"{x['name']} [{x['observed_mz']:.6f}]" for x in hit['glycan']) if hit else '',
                 _glyconuc_rna_weighted_ppm=hit['rna_ppm'] if hit else np.nan,
                 _glyconuc_glycan_weighted_ppm=hit['glycan_ppm'] if hit else np.nan,
                 glyconuc_scan_id=scan.native_id if scan else '',glyconuc_scan_rt=scan.rt if scan else np.nan,
                 ms2_matched_scans=int(bool(op)),ms2_nearest_diagnostic_ions=len(hit['rna'])+len(hit['glycan']) if hit else 0,
                 ms2_selected_diagnostic_peak_count=len(hit['rna'])+len(hit['glycan']) if hit else 0,ms2_evidence_loaded=True,
                 _glyconuc_ownership_pass=bool(op),_glyconuc_rejection_reason='' if op else reasons[pos],
                 _glyconuc_evidence_json=json.dumps(hit,separators=(',',':')) if hit else '')
        records.append(rec)
        if display_cache is not None:
            key=(round(float(f.rt),5),round(float(f.observed_mz),5),str(f.code),int(f.charge))
            display_cache[key]=[dict(scan=scan,fragments=[dict(x,family='RNA') for x in hit['rna']]+[dict(x,family='Glycan') for x in hit['glycan']],glyco_nucleoside_evidence=True)] if op else []
    out=df.copy()
    for col in dict.fromkeys(k for r in records for k in r):out[col]=[r[col] for r in records]
    out.attrs['glyconuc_scan_audit']=audit;out.attrs['glyconuc_conflicts']=conflicts
    return out


def confirmation_mask(df):
    required=['glyconuc_confirmation','_glyconuc_ownership_pass','_glyconuc_evidence_json',
              '_glyconuc_rna_weighted_ppm','_glyconuc_glycan_weighted_ppm','glyconuc_scan_id',
              'glyconuc_scan_rt','peak_start_rt','peak_end_rt']
    if any(k not in df for k in required):return pd.Series(False,index=df.index)
    # pandas propagates attrs by deepcopy for every iterrows Series. The
    # independent scan audit can be large; do not recopy it for each feature.
    clean=df.copy(deep=False)
    clean.attrs={}
    result=[]
    for _,f in clean.iterrows():
        try:
            proof=json.loads(f._glyconuc_evidence_json)
            owner=f._glyconuc_ownership_pass
            owner_pass=bool(owner==True or (isinstance(owner,str) and owner.lower()=='true'))
            ok=(f.glyconuc_confirmation=='Confirmed' and owner_pass
                and proof['passed'] and proof['ms1'] is not None and proof['rna'] and proof['glycan']
                and int(proof['feature_id'])==int(f.feature_id) and proof['code']==str(f.code) and float(proof['ms1_rt'])==float(f.rt)
                and proof['scan_id']==f.glyconuc_scan_id and float(proof['ms2_rt'])==float(f.glyconuc_scan_rt)
                and float(f.peak_start_rt)<=float(f.glyconuc_scan_rt)<=float(f.peak_end_rt)
                and abs(float(proof['ms2_rt'])-float(f.rt))*60<=float(proof['rt_limit_seconds'])+1e-10
                and float(f.peak_start_rt)<=float(proof['ms1']['rt'])<=float(f.peak_end_rt)
                and float(proof['ms1']['intensity'])>0 and abs(float(proof['ms1']['error_ppm']))<=10
                and float(proof['isolation_lower'])<=float(f.theoretical_mz)<=float(proof['isolation_upper'])
                and float(proof['isolation_lower'])<=float(f.observed_mz)<=float(proof['isolation_upper'])
                and abs(float(f._glyconuc_rna_weighted_ppm))<=20 and abs(float(f._glyconuc_glycan_weighted_ppm))<=20
                and all(abs(float(h['mass_error_ppm']))<=20 and float(h['relative_intensity'])>=.001 for family in ('rna','glycan') for h in proof[family])
                and not ({h['source_index'] for h in proof['rna']}&{h['source_index'] for h in proof['glycan']})
                and str(f.get('glycan_quant_role',''))!='charge_member')
            result.append(bool(ok))
        except (KeyError,ValueError,TypeError,AttributeError):result.append(False)
    return pd.Series(result,index=df.index,dtype=bool)


def display_record(row,scan,entry,method):
    from .glyco_nucleoside import _targets,default_signatures
    if scan is None or str(row.get('glyconuc_scan_id',''))!=scan.native_id:return []
    if not bool(confirmation_mask(pd.DataFrame([row])).iloc[0]) or not covers(scan,row,method):return []
    hit=joint_hits(scan,_targets(entry,*default_signatures()),float(method.get('ms2_fragment_ppm',20)))
    if not hit['passed']:return []
    proof=json.loads(row['_glyconuc_evidence_json'])
    if (scan.isolation_lower!=proof['isolation_lower'] or scan.isolation_upper!=proof['isolation_upper']
            or experiment(scan)!=proof['experiment_id']):return []
    for family in ('rna','glycan'):
        if {(x['source_index'],x['observed_mz'],x['intensity']) for x in hit[family]}!={(x['source_index'],x['observed_mz'],x['intensity']) for x in proof[family]}:return []
    return [dict(scan=scan,rt_delta_seconds=abs(scan.rt-float(row.rt))*60,precursor_mass_error_ppm=None,
                 fragments=[dict(x,family='RNA') for x in hit['rna']]+[dict(x,family='Glycan') for x in hit['glycan']],
                 glyco_nucleoside_evidence=True)]


def quantify_confirmed(native,args,kwargs,rows,method,out):
    from dataclasses import asdict,fields
    from .pipeline import Candidate
    from .scan_store import cached,prime
    from .glyco_nucleoside import annotate
    path=args[0];candidates=args[1];store=cached(path)
    if store is None:prime(path);store=cached(path)
    frame=pd.DataFrame([asdict(c) for c in sorted(candidates,key=lambda c:c.rt)],columns=[f.name for f in fields(Candidate)]).sort_values('rt').reset_index(drop=True)
    frame['feature_id']=np.arange(1,len(frame)+1)
    evidence=annotate(frame,store['ms2'],rows,method,ms1=store['ms1'],ms1_ids=store['ms1_ids'])
    scan_audit=evidence.attrs.get('glyconuc_scan_audit',[])
    conflicts=evidence.attrs.get('glyconuc_conflicts',[])
    evidence.attrs={}
    accepted=confirmation_mask(evidence)
    private=[c for c in evidence if c not in frame]
    lookup={_key(f):{c:f[c] for c in private} for _,f in evidence.iterrows()}
    accepted_keys={_key(f) for _,f in evidence.loc[accepted].iterrows()}
    retained=[]
    for c in candidates:
        c._glyconuc_record=lookup[_key(c)]
        if _key(c) in accepted_keys:retained.append(c)
        else:
            c.volume=0.;c.peak_area=0.;c.area=0.;c.quant_height=0.;c.quant_ion_count=0;c.quant_ions=''
    out=Path(out)
    (out/'glyconuc_scan_audit.json').write_text(json.dumps(scan_audit))
    (out/'glyconuc_ownership_conflicts.json').write_text(json.dumps(conflicts))
    evidence[['feature_id','code','rt','glyconuc_confirmation','_glyconuc_rejection_reason']].to_csv(out/'glyconuc_prequant_gate.csv',index=False)
    (out/'glyconuc_quant_gate.json').write_text(json.dumps(dict(Candidates=len(candidates),Confirmed_Entering_Native_Quant=len(retained),Rejected=len(candidates)-len(retained))))
    from .glyconuc_integration_bounds import active
    token=active.set(True)
    try:
        native(args[0],retained,*args[2:],**kwargs)
    finally:
        active.reset(token)
    return candidates


def attach_records(df,candidates):
    lookup={_key(c):getattr(c,'_glyconuc_record',{}) for c in candidates}
    records=[lookup[_key(f)] for _,f in df.iterrows()];out=df.copy()
    for col in dict.fromkeys(k for r in records for k in r):out[col]=[r.get(col,np.nan) for r in records]
    mask=confirmation_mask(out)&(pd.to_numeric(out.volume,errors='coerce')>0)&(pd.to_numeric(out.peak_area,errors='coerce')>0)&(pd.to_numeric(out.height,errors='coerce')>0)
    out.loc[~mask & out.glyconuc_confirmation.eq('Confirmed'),'_glyconuc_rejection_reason']='native quantification/deduplication did not retain a positive feature'
    out.loc[~mask,'glyconuc_confirmation']='Not confirmed'
    out.loc[~mask,['volume','peak_area','area','quant_height']]=0.
    return out
