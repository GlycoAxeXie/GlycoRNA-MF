"""Reference-independent composition-level ion accounting (v0.88 pilot).

Combines overlapping windows of a single composition instead of assigning the
shared intensity to an arbitrary midpoint. A physical charge/isotope XIC is
integrated at most once in each resulting molecular-feature group. Near-isobar
cross-composition ownership is *reported*, not guessed. Not an MH-compatible
replacement for feature_volume.integrate_feature.
"""
from collections import defaultdict
import numpy as np
from .peak_groups import _area

def _component(rows, gap=0.0):
    """Transitive interval union, retaining all original contributors."""
    rows=sorted(rows,key=lambda r:(float(r['rt_start']),float(r['rt_end'])))
    out=[]
    for r in rows:
        a=float(r['rt_start']);b=float(r['rt_end'])
        if b<a: raise ValueError('RT end precedes start')
        if out and a<=out[-1]['end']+gap:
            o=out[-1];o['end']=max(o['end'],b);o['members'].append(r)
        else:out.append({'start':a,'end':b,'members':[r]})
    return out

def reconcile_composition_groups(rows, rt, ion_traces, *, boundary_gap=0.0,
                                 ion_centers=None, ppm=10., coelution_tolerance=.15):
    """Return one accounting record per connected RT window of each composition.

    ion_traces[code] maps (z,isotope) -> raw XIC sampled at 'rt'; charges are
    *never* added into Peak Area (area_by_charge returned separately), while
    each distinct (charge,isotope) is counted only once in experimental Volume.
    If two distinct compositions have potentially overlapping extraction m/z
    windows and RT windows, both are flagged as ambiguous; their Volume is not
    asserted as resolved or cross-composition de-duplicated.
    """
    t=np.asarray(rt,float)
    if len(t)<2 or np.any(np.diff(t)<=0):raise ValueError('RT must be increasing')
    bycode=defaultdict(list)
    for row in rows:bycode[str(row['code'])].append(row)
    result=[]
    for code, rr in sorted(bycode.items()):
        if code not in ion_traces:raise ValueError('Missing raw XIC for '+code)
        for component in _component(rr,boundary_gap):
            a,b=component['start'],component['end']
            lo=int(np.searchsorted(t,a,'left'));hi=int(np.searchsorted(t,b,'right'))-1
            lo=max(0,min(lo,len(t)-1));hi=max(lo,min(hi,len(t)-1))
            area_by_charge={};ions={};total=0.
            for key,y in sorted(ion_traces[code].items()):
                z,k=int(key[0]),int(key[1]); y=np.asarray(y,float)
                if len(y)!=len(t):raise ValueError('XIC length mismatch')
                val=_area(t,y,lo,hi)
                ions[f'z{z}:M+{k}']=val
                total+=val
                if k==0:area_by_charge[z]=val
            result.append({'code':code,'rt_start':float(t[lo]),'rt_end':float(t[hi]),
                'source_rows':len(component['members']),
                'source_apex_rts':';'.join(str(m.get('apex_rts',m.get('representative_rt',''))) for m in component['members']),
                'area_by_charge':area_by_charge,'experimental_unique_ion_volume':total,
                'ion_contributions':ions,'cross_composition_conflict':False,
                'validated_volume':False})
    if ion_centers:
        for i,x in enumerate(result):
            for y in result[i+1:]:
                if x['code']==y['code'] or x['rt_end']+coelution_tolerance<y['rt_start'] or y['rt_end']+coelution_tolerance<x['rt_start']:continue
                a=ion_centers.get(x['code'],{});b=ion_centers.get(y['code'],{})
                collision=any(abs(float(m)-float(n))<=max(float(m),float(n))*ppm*2e-6
                    for m in a.values() for n in b.values())
                if collision:x['cross_composition_conflict']=y['cross_composition_conflict']=True
    for r in result:
        # A chained union can bridge several real chromatographic peaks; do not
        # certify an interval merely because its old windows overlap.
        r['chained_window_ambiguity']=bool(r['source_rows']>1 and r['rt_end']-r['rt_start']>1.20)
        r['safe_to_sum_volume']=not (r['cross_composition_conflict'] or r['chained_window_ambiguity'])
        r['reported_volume']=r['experimental_unique_ion_volume'] if r['safe_to_sum_volume'] else float('nan')
        r['caveat']='Pilot raw-XIC integral, not MassHunter matched or validated molecular-feature volume'
    return result
