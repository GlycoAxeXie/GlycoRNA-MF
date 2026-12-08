"""Identified-isotope composition area accounting.

Each feature sums accepted isotope-channel areas in its representative charge.
Different RT isomers add to the composition area *within that charge only*.
Adjacent candidate windows receive disjoint RT ownership so a single ion
trace/time interval is not counted twice. Volume is intentionally untouched.
"""
from collections import defaultdict
import numpy as np


def assign_composition_areas(features, results, area_profiles=None):
    """Update peak area and per-composition/charge sums, without touching volume.

    Profiles contain RT and accepted channel traces (legacy four-tuples supported).
    Ownership splitting is used only where same composition and charge have
    overlapping candidate bounds. Adjacent RT isomers are otherwise retained.
    """
    if len(features) != len(results):
        raise ValueError('Feature/result length mismatch')
    grouped=defaultdict(list)
    for i,f in enumerate(features):
        if f.get('glycan_quant_role')=='charge_member':continue
        grouped[(str(f['code']), int(f['charge']))].append(i)
    if area_profiles is not None:
        for key, ids in grouped.items():
            ids.sort(key=lambda i: float(features[i]['rt']))
            for rank,i in enumerate(ids):
                profile=area_profiles[i]
                if len(profile)==2:
                    t,channels=profile
                    t=np.asarray(t,dtype=float)
                    low=-np.inf if rank==0 else (float(features[ids[rank-1]]['rt'])+float(features[i]['rt']))/2
                    high=np.inf if rank==len(ids)-1 else (float(features[i]['rt'])+float(features[ids[rank+1]]['rt']))/2
                    summed=0.
                    for y,start,end in channels:
                        y=np.asarray(y,dtype=float)
                        if len(t)!=len(y) or len(t)<2:continue
                        a=max(start,low,float(t[0]));z=min(end,high,float(t[-1]))
                        if z<=a:continue
                        left=int(np.searchsorted(t,a,'left'));right=int(np.searchsorted(t,z,'right'))-1
                        tseg=np.r_[a,t[(t>a)&(t<z)],z]
                        edge_a=float(np.interp(a,t,y));edge_z=float(np.interp(z,t,y))
                        maximum=float(np.max(y[left:right+1])) if right>=left else max(edge_a,edge_z)
                        baseline=min(edge_a,edge_z) if min(edge_a,edge_z)<.8*max(maximum,1.) else 0.
                        yseg=np.maximum(np.interp(tseg,t,y)-baseline,0.)
                        summed+=float(np.trapezoid(yseg,tseg*60.))
                    results[i]['peak_area']=summed
                    continue
                t,y,l,r=profile
                t=np.asarray(t,dtype=float);y=np.asarray(y,dtype=float)
                if len(t)<2 or r<=l:
                    results[i]['peak_area']=0.0
                    continue
                low=-np.inf if rank==0 else (float(features[ids[rank-1]]['rt'])+float(features[i]['rt']))/2
                high=np.inf if rank==len(ids)-1 else (float(features[i]['rt'])+float(features[ids[rank+1]]['rt']))/2
                # Integrate a fractional boundary segment exactly once per
                # adjacent pair. Keep baseline local to the acquired profile.
                a=max(float(t[l]),low);z=min(float(t[r]),high)
                if z<=a:
                    results[i]['peak_area']=0.0
                    continue
                tseg=np.r_[a,t[(t>a)&(t<z)],z]
                # Use endpoint background, not the minimum of an all-peak plateau.
                # A flat-top signal has no observed local baseline; do not
                # subtract its entire intensity. Baseline remains conservative.
                edges=(float(y[l]),float(y[r]))
                baseline=min(edges) if min(edges)<0.8*max(float(np.max(y[l:r+1])),1.) else 0.0
                yseg=np.maximum(np.interp(tseg,t,y)-baseline,0.)
                results[i]['peak_area']=float(np.trapezoid(yseg,tseg*60.))
    bycharge={key:sum(max(0.,float(results[i].get('peak_area',0.))) for i in ids)
              for key,ids in grouped.items()}
    for i,f in enumerate(features):
        if f.get('glycan_quant_role')=='charge_member':
            results[i].update(peak_area=0.,summed_glycan_peak_area=0.,composition_area_charge=int(f['charge']),composition_area_feature_count=0,composition_area_scope='charge_member_no_quant')
            continue
        key=(str(f['code']),int(f['charge']))
        results[i]['summed_glycan_peak_area']=bycharge[key]
        results[i]['composition_area_charge']=key[1]
        results[i]['composition_area_feature_count']=len(grouped[key])
        results[i]['composition_area_scope']='single_charge_identified_isotopes_isomer_sum'
    return results
