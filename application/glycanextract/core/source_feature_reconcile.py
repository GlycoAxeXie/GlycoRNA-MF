"""Deduplicate proven same-composition molecular features by raw source identity.

Only the feature ownership record changes. Detection, scoring, MS2, all
integrator formulas and every independently assigned candidate stay intact.
"""
from collections import defaultdict
import json
import numpy as np


def _key(f):
    return f'{f.code}|z{int(f.charge)}|{float(f.rt):.9f}'


def reconcile(features, scans, ppm):
    if len(features)<2:return []
    times=np.asarray([s[0] for s in scans],float)
    bycode=defaultdict(list)
    for i,f in enumerate(features):
        if f.glycan_quant_role!='charge_member' and float(f.volume)>0:
            bycode[str(f.code)].append(i)
    potential=[]
    for indices in bycode.values():
        indices.sort(key=lambda i:float(features[i].rt))
        for rank,i in enumerate(indices):
            a=features[i]
            for j in indices[rank+1:]:
                b=features[j]
                if float(b.rt)-float(a.rt)>.4:break
                if int(a.charge)==int(b.charge):continue
                if abs(float(a.quant_apex_rt)-float(b.quant_apex_rt))>1e-7:continue
                wa=float(a.quant_rt_end)-float(a.quant_rt_start);wb=float(b.quant_rt_end)-float(b.quant_rt_start)
                overlap=max(0.,min(float(a.quant_rt_end),float(b.quant_rt_end))-max(float(a.quant_rt_start),float(b.quant_rt_start)))
                if min(wa,wb)<=0 or overlap/min(wa,wb)<.8:continue
                potential.append((i,j,overlap/min(wa,wb)))
    involved={i for pair in potential for i in pair[:2]}
    sources={};strength={}
    for i in involved:
        f=features[i];locations={}
        for ion in json.loads(getattr(f,'_quant_ion_details','[]')):
            target=float(ion['mz']);lo=float(ion['rt_start']);hi=float(ion['rt_end'])
            for scan_idx in range(int(np.searchsorted(times,lo-1e-7)),int(np.searchsorted(times,hi+1e-7,'right'))):
                _,mz,intensity=scans[scan_idx];tol=target*float(ppm)*1e-6
                left=int(np.searchsorted(mz,target-tol,'left'));right=int(np.searchsorted(mz,target+tol,'right'))
                for point in range(left,right):
                    if intensity[point]>0:
                        key=(scan_idx,point);locations[key]=max(locations.get(key,0.),float(intensity[point]))
        sources[i]=locations;strength[i]=sum(locations.values())
    certified={};proof=[]
    for i,j,overlap in potential:
        a=sources[i];b=sources[j]
        if min(len(a),len(b))<10:continue
        common=a.keys()&b.keys();count=len(common)
        if count<10 or count/max(len(a),len(b))<.8:continue
        shared=sum(min(a[key],b[key]) for key in common)
        if min(strength[i],strength[j])<=0 or shared/max(strength[i],strength[j])<.8:continue
        certified[frozenset((i,j))]=dict(shared_scans=len({x[0] for x in common}),shared_source_count=count,
            source_count_a=len(a),source_count_b=len(b),bilateral_source_fraction=count/max(len(a),len(b)),
            shared_intensity_fraction=shared/max(strength[i],strength[j]),boundary_overlap=overlap)
    # Complete linkage prevents transitive chaining of chromatographic isomers.
    groups=[];assigned=set()
    # Prefer the representative whose detected apex is its actual integrated
    # apex; this anchors ownership to the physical peak identity. Only then
    # use native score/height as deterministic ties.
    rank=lambda i:(abs(float(features[i].rt)-float(features[i].quant_apex_rt)),
                   -float(np.clip(max(float(features[i].score_physics_total),float(features[i].score_model_total)),0,100)),
                   -float(features[i].height),i)
    for i in sorted(involved,key=rank):
        if i in assigned:continue
        group=[i];assigned.add(i)
        for j in sorted(involved-assigned,key=rank):
            if all(frozenset((j,k)) in certified for k in group):group.append(j);assigned.add(j)
        if len(group)>1:groups.append(group)
    for group in groups:
        owner=features[group[0]];owner_key=_key(owner)
        for i in group[1:]:
            member=features[i];p=certified[frozenset((group[0],i))]
            proof.append(dict(owner=owner_key,member=_key(member),owner_score=float(owner.score),member_score=float(member.score),
                removed_volume=float(member.volume),preserved_volume=float(owner.volume),**p))
            member.glycan_quant_role='charge_member';member.glycan_quant_owner=owner_key
            member.glycan_quant_group=owner.glycan_quant_group
            member.glycan_quant_member_count=len(group)
            member.volume=0.;member.peak_area=0.;member.area=0.;member.quant_height=0.
            member.quant_ion_count=0;member.quant_ions=''
            member.quant_ownership_status='same_composition_same_raw_source_charge_member'
        owner.glycan_quant_member_count=len(group)
    if proof:
        # Recompute bookkeeping only; retained owner's integrals remain exact.
        total=sum(max(0.,float(f.volume)) for f in features) or 1.
        code_volume=defaultdict(float);code_charge=defaultdict(float);code_area=defaultdict(float);charge_count=defaultdict(int)
        for f in features:
            code_volume[str(f.code)]+=max(0.,float(f.volume))
            code_charge[(str(f.code),int(f.charge))]+=max(0.,float(f.volume))
            if f.glycan_quant_role!='charge_member':
                key=(str(f.code),int(f.charge));code_area[key]+=max(0.,float(f.peak_area));charge_count[key]+=1
        for f in features:
            code=str(f.code);key=(code,int(f.charge));f.summed_glycan_volume=code_volume[code]
            f.summed_glycan_relative_pct=100.*code_volume[code]/total
            f.relative_abundance_pct=100.*max(0.,float(f.volume))/code_charge[key] if code_charge[key] else 0.
            if f.glycan_quant_role=='charge_member':
                f.summed_glycan_peak_area=0.;f.composition_area_feature_count=0
                f.composition_area_scope='charge_member_no_quant'
            else:
                f.summed_glycan_peak_area=code_area[key]
                f.composition_area_feature_count=charge_count[key]
    return proof
