"""Experimental, reference-blind chromatographic group accounting.

This module does NOT equate local maxima with chemically confirmed isomers.
Original candidate records are retained for auditing; each unresolved group
receives one area per representative charge and one non-overlapping molecular
feature volume. Existing v0.83/v0.86 quantitation remains the default.
"""
from __future__ import annotations
from collections import defaultdict
import numpy as np


def _smooth(x):
    x=np.asarray(x,float)
    if len(x)<3:return x.copy()
    a=x.copy(); a[1:-1]=(x[:-2]+2*x[1:-1]+x[2:])/4
    return a


def group_candidates(features, rt, mono_by_key, max_gap_min=.40, min_valley_fraction=.35,
                     min_boundary_overlap_fraction=.0):
    """Group unresolved local apex hypotheses by composition AND charge.

    A continuous non-baseline valley alone cannot establish two distinct
    compounds. A nearly baseline-resolved valley separates groups. A pair
    must have overlapping/touching raw candidate bounds, and their apexes
    cannot be more than max_gap_min apart. This criterion is experimental.
    """
    rt=np.asarray(rt,float)
    groups=defaultdict(list)
    for i,f in enumerate(features):groups[(str(f['code']),int(f['charge']))].append(i)
    out=[]
    for key,ids in groups.items():
        y=_smooth(mono_by_key[key]); ids.sort(key=lambda i:float(features[i]['rt']))
        group=[ids[0]]
        for i in ids[1:]:
            j=group[-1];a=features[j];b=features[i]
            t0=float(a['rt']); t1=float(b['rt'])
            p0=int(np.argmin(abs(rt-t0)));p1=int(np.argmin(abs(rt-t1)))
            if p1<p0:p0,p1=p1,p0
            valley=float(np.min(y[p0:p1+1]))
            weaker=max(1e-9,min(float(y[p0]),float(y[p1])))
            ratio=valley/weaker
            overlap=(min(float(a['peak_end_rt']),float(b['peak_end_rt']))-
                     max(float(a['peak_start_rt']),float(b['peak_start_rt'])))
            step=float(np.median(np.diff(rt))) if len(rt)>1 else 0.0
            linked=t1-t0<=max_gap_min and ratio>=min_valley_fraction and overlap>=min_boundary_overlap_fraction-max(.12,2*step)
            if linked:group.append(i)
            else:
                out.append(dict(key=key, indices=group, valley_ratio=ratio, status='unresolved' if len(group)>1 else 'single'))
                group=[i]
        out.append(dict(key=key,indices=group,status='unresolved' if len(group)>1 else 'single'))
    return sorted(out,key=lambda g:min(float(features[i]['rt']) for i in g['indices']))


def _window_bounds(t,y,group,features,floor_fraction=.02):
    """Expand a group around all member apexes to a common near-baseline edge.

    Does not cut between local maxima. Nonadjacent resolved groups receive
    separate windows; their overlap must be resolved upstream or flagged.
    """
    s=_smooth(y)
    a=min(int(np.argmin(abs(t-float(features[i]['rt'])))) for i in group)
    b=max(int(np.argmin(abs(t-float(features[i]['rt'])))) for i in group)
    maximum=max(float(np.max(s[a:b+1])),1e-12)
    floor=maximum*floor_fraction
    l=a;r=b
    while l>0 and s[l-1]>floor:l-=1
    while r<len(t)-1 and s[r+1]>floor:r+=1
    return l,r


def _area(t,y,l,r):
    """Experimental no-overwrite area; one XIC, one group, one RT window.

    Endpoint-minimum baseline approximates manual bounds; Skyline's actual
    baseline/transition integration is NOT asserted to be reproduced.
    """
    if r<=l:return 0.0
    yi=np.asarray(y[l:r+1],float)
    baseline=min(float(yi[0]),float(yi[-1]))
    return float(np.trapezoid(np.maximum(yi-baseline,0.),np.asarray(t[l:r+1])*60.))


def integrate_groups(features, groups, t, mono_by_key, ion_by_composition,
                     *, area_floor=.02, volume_floor=.02):
    """Reintegrate one full chromatographic group; no midpoint allocation.

    `ion_by_composition[code]` maps (charge,isotope) to raw per-scan XIC.
    Each z/iso ion channel is integrated once per group. Cross-composition
    near-isobaric ownership remains UNRESOLVED and is flagged, not hidden.
    """
    t=np.asarray(t,float)
    output=[]
    seen=set()
    for g in groups:
        key=g['key'];ids=g['indices']; code,charge=key
        y=np.asarray(mono_by_key[key],float)
        l,r=_window_bounds(t,y,ids,features,area_floor)
        area=_area(t,y,l,r)
        component_ions=ion_by_composition.get(code,{})
        # All isotopic and available charge channels contribute to Volume, not
        # Peak Area. A single channel is never counted twice inside this group.
        volume=0.0;details=[]
        for ion,trace in sorted(component_ions.items()):
            trace=np.asarray(trace,float)
            q=float(np.max(trace[l:r+1])) if r>=l else 0
            if q<=0:continue
            # Limit ion bounds to group edges and avoid unrelated distant ions.
            active=np.flatnonzero(trace[l:r+1]>=max(1.,q*volume_floor))
            if not len(active):continue
            il=l+int(active[0]);ir=l+int(active[-1]); val=_area(t,trace,il,ir)
            volume+=val;details.append((ion,val))
        output.append(dict(code=code,charge=charge,apex_rts=';'.join(str(features[i]['rt']) for i in ids),
                           merged_candidate_count=len(ids),candidate_indices=';'.join(map(str,ids)),
                           representative_rt=float(features[max(ids,key=lambda i:float(features[i].get('height',0)))]['rt']),
                           rt_start=float(t[l]),rt_end=float(t[r]),peak_area=area,
                           experimental_group_volume=volume,ions_used=len(details),
                           integration_scope='one_contiguous_group_no_midpoint',
                           caveat='experimental; cross-composition ion aliasing not resolved'))
    # If independently detected group windows overlap, the raw signal cannot
    # be uniquely assigned without extra evidence. Do NOT silently split at a
    # midpoint or pretend the sum is de-duplicated. Mark totals unavailable.
    bykey=defaultdict(list)
    for row in output:bykey[(row['code'],row['charge'])].append(row)
    for key,rows in bykey.items():
        rows.sort(key=lambda row:row['rt_start'])
        for left,right in zip(rows,rows[1:]):
            if right['rt_start'] < left['rt_end']-1e-9:
                left['unresolved_window_overlap']=True
                right['unresolved_window_overlap']=True
    for row in output:
        row.setdefault('unresolved_window_overlap',False)
        if row['unresolved_window_overlap']:
            row['caveat'] += '; adjacent group windows overlap; totals NOT validated'
    # Sum isomer groups in a charge-specific composition total, NOT across charges.
    sums=defaultdict(float)
    for row in output:sums[(row['code'],row['charge'])]+=row['peak_area']
    for row in output:
        key=(row['code'],row['charge'])
        row['composition_charge_area']=(float('nan') if any(x['unresolved_window_overlap'] for x in bykey[key])
                                        else sums[key])
    return output
