"""Conservative final integration, after the original scientific pipeline has returned.

Only the four approved public fields are mutated. A replay guard prevents a
changed extraction, ion assignment, baseline, or ownership rule from entering
this strictly isolated path. Uncertain features retain their original bounds.
"""
from __future__ import annotations
import json
from collections import defaultdict
import numpy as np
from scipy.ndimage import gaussian_filter1d
from .mzml import iter_ms1
from .extraction import extract_window
from .extraction import extract_tracked_intensities
from .quantitation import _targets
from .mh_baseline import shape, area, baseline


def _edge(s, raw, p, direction, limit, floor, noise):
    """Find a sustained return to noise or a confirmed valley before a new peak."""
    i = p
    valley = p
    while 0 <= i + direction < len(s) and (i + direction >= limit if direction < 0 else i + direction <= limit):
        i += direction
        if s[i] < s[valley]:
            valley = i
        following = [i + direction * k for k in range(3)]
        if all(0 <= j < len(s) and (j >= limit if direction < 0 else j <= limit) for j in following):
            if all(s[j] <= floor for j in following):
                return i
            # A sustained rise is an independent chromatographic peak, not a
            # one-scan fluctuation of a long tail. Split at its preceding valley.
            rise = [float(s[j]) for j in following]
            if (i != valley and all(rise[k + 1] > rise[k] for k in range(2))
                    and rise[-1] > max(1.7 * float(s[valley]), float(s[valley]) + 5 * noise)
                    and rise[-1] > floor + 5 * noise):
                # Smoothing can pull a sharp valley one scan toward its next
                # apex. Place the integration split at the raw minimum nearby.
                a=max(0,valley-1);b=min(len(raw),valley+2)
                return a+int(np.argmin(raw[a:b]))
    return None


def _boundary(t, raw, apex, old_start, old_end, neighbors):
    if len(t)<7 or not t[0] < apex < t[-1]: return None
    sm=gaussian_filter1d(np.asarray(raw,float),1.0)
    slope=np.gradient(sm,t)
    curvature=np.gradient(slope,t)
    p=int(np.argmin(abs(t-apex)))
    if sm[p]<=0:return None
    low=sm[sm <= np.quantile(sm,.25)]
    background=float(np.median(low))
    noise=1.4826*float(np.median(abs(low-background))) if len(low) else 0.
    # Absolute local noise, never a percentage of a high apex. A high valley
    # between two real peaks is handled by the neighbor cap below.
    floor=background+3*noise
    lcap=0;rcap=len(t)-1
    for other in neighbors:
        if other < apex:
            q=int(np.argmin(abs(t-other)))
            if q<p:lcap=max(lcap,q+int(np.argmin(sm[q:p+1])))
        elif other > apex:
            q=int(np.argmin(abs(t-other)))
            if q>p:rcap=min(rcap,p+int(np.argmin(sm[p:q+1])))
    left=_edge(sm,raw,p,-1,lcap,floor,noise);right=_edge(sm,raw,p,1,rcap,floor,noise)
    # A valley requires a signed slope transition and nonnegative local
    # curvature; isolated single-scan bounces are not chromatographic splits.
    if left is not None and left>0 and left<len(t)-1 and sm[left]>floor:
        if not (slope[left-1]<0<slope[left+1] and curvature[left]>0):left=None
    if right is not None and right>0 and right<len(t)-1 and sm[right]>floor:
        if not (slope[right-1]<0<slope[right+1] and curvature[right]>0):right=None
    # The neighboring apex may be closer than three scans to the valley.
    # Accept that valley only if the raw trace actually rises into that apex.
    if left is None and lcap>0 and sm[lcap]<sm[p] and sm[lcap]<sm[max(0,lcap-1)]:left=lcap
    if right is None and rcap<len(t)-1 and sm[rcap]<sm[p] and sm[rcap]<sm[min(len(t)-1,rcap+1)]:right=rcap
    # Each side can be settled independently; lack of evidence on the leading
    # edge must not prevent a justified trailing-edge correction.
    old_left=int(np.argmin(abs(t-old_start)))
    old_right=int(np.argmin(abs(t-old_end)))
    prior_inside=any(old_start<x<apex for x in neighbors)
    next_inside=any(apex<x<old_end for x in neighbors)
    if left is None or (left>old_left and not prior_inside):left=old_left
    if right is None or (right<old_right and not next_inside):right=old_right
    if not left<p<right:return None
    start,end=float(t[left]),float(t[right])
    # A contraction is permitted only to remove a verified neighboring apex
    # that was already inside the original interval.
    if (start>old_start and not prior_inside) or (end<old_end and not next_inside):return None
    if not (start < apex < end):return None
    if any(start < x < end for x in neighbors):return None
    if abs(start-old_start)<1e-10 and abs(end-old_end)<1e-10:return None
    # A boundary change must capture genuine additional raw ion signal.
    if left<old_left or right>old_right:
        extra=np.r_[np.asarray(raw[left:old_left],float),np.asarray(raw[old_right+1:right+1],float)]
        if not len(extra) or not np.any(extra>floor):return None
    return left,right


def _tracked_volume_replay(mzml_path,state,t,l,r,factor,spacing_mz,spacing_ppm):
    """Replay the existing precision extractor only for a failed native replay."""
    mzs=[float(d['mz']) for d in state['details']]
    values=[[] for _ in mzs]
    for rt,mz,intensity in iter_ms1(mzml_path):
        if rt<t[0] or rt>t[-1]:continue
        observed=extract_tracked_intensities(mz,intensity,mzs,spacing_mz,spacing_ppm)
        for dest,v in zip(values,observed):dest.append(float(v))
    if any(len(v)!=len(t) for v in values):return None
    original=(t>=float(state['feature'].peak_start_rt)-.7)&(t<=float(state['feature'].peak_end_rt)+.7)
    replay=0.;volume=0.
    for d,raw in zip(state['details'],values):
        y=np.maximum(np.asarray(raw,float)-.65*np.quantile(np.asarray(raw)[original],.05),0.)
        il=int(np.searchsorted(t,float(d['rt_start']),'left'))
        ir=int(np.searchsorted(t,float(d['rt_end']),'right'))-1
        replay+=float(np.trapezoid(y[il:ir+1],t[il:ir+1]*60.)) if ir>il else 0.
        volume+=area(t,y,l,r,factor)
    return replay,volume


def apply(mzml_path,candidates,ppm,extraction_mode,output_dir,spacing_mz=.0015,spacing_ppm=15.):
    from pathlib import Path
    directory=Path(output_dir);directory.mkdir(parents=True,exist_ok=True)
    eligible=[];rts=[]
    from .glycan_ms1_evidence import PEAK_SUPPORT_REASONS
    original_intervals=defaultdict(list)
    by_code=defaultdict(list)
    # The same compound can have another independent peak at another charge.
    for c in candidates:
        by_code[c.code].append(c)
        original_intervals[(c.code,c.charge)].append((float(c.rt),float(c.peak_start_rt),float(c.peak_end_rt), c.ms1_admission_reason))
    for index,c in enumerate(candidates):
        if c.volume<=0 or c.peak_area<=0 or c.glycan_quant_role=='charge_member' or c.near_mass_exclude_ions!='[]':continue
        try:details=json.loads(c._quant_ion_details)
        except (AttributeError,TypeError,ValueError):continue
        if not details:continue
        f=vars(c)
        mono=next((mz for z,k,mz in _targets(f,8,charges=(int(c.charge),)) if z==int(c.charge) and k==0),None)
        if mono is None:continue
        old_lo=float(c.peak_start_rt)-.45;old_hi=float(c.peak_end_rt)+.45
        lo=float(c.peak_start_rt)-1.5;hi=float(c.peak_end_rt)+1.5
        targets=[float(mono)]+[float(d['mz']) for d in details]
        state=dict(index=index,feature=c,details=details,targets=targets,t=[],values=[[] for _ in targets],lo=lo,hi=hi,old_lo=old_lo,old_hi=old_hi)
        eligible.append(state);rts.append((lo,hi,len(eligible)-1))
    starts=sorted((s['lo'],i) for i,s in enumerate(eligible));ends=sorted((s['hi'],i) for i,s in enumerate(eligible))
    active=set();left=right=0
    for rt,mz,intensity in iter_ms1(mzml_path):
        while left<len(starts) and starts[left][0]<=rt:active.add(starts[left][1]);left+=1
        while right<len(ends) and ends[right][0]<rt:active.discard(ends[right][1]);right+=1
        for i in sorted(active):
            state=eligible[i];state['t'].append(float(rt))
            for dest,target in zip(state['values'],state['targets']):
                v,_=extract_window(mz,intensity,target,ppm,extraction_mode)
                dest.append(float(v))
    accepted=[];reasons=defaultdict(int);rejected_rows=[]
    def reject(state,reason,**evidence):
        c=state['feature'];reasons[reason]+=1
        rejected_rows.append(dict(index=state['index'],code=c.code,charge=c.charge,rt=c.rt,
                                  old_rt_start=c.peak_start_rt,old_rt_end=c.peak_end_rt,
                                  old_peak_area=c.peak_area,old_volume=c.volume,
                                  reason=reason,**evidence))
    for state in eligible:
        c=state['feature'];t=np.asarray(state['t'],float)
        if len(t)<7:reject(state,'short_trace',scan_count=len(t));continue
        mono=np.asarray(state['values'][0],float)
        resolved = c.ms1_admission_reason not in PEAK_SUPPORT_REASONS
        # A peak with sparse isotope evidence cannot move the boundaries of
        # a neighbor that already had consecutive measured support.
        peers = [other for other in by_code[c.code]
                 if not resolved or other.ms1_admission_reason not in PEAK_SUPPORT_REASONS]
        peer_rts = [float(other.rt) for other in peers]
        neighbors=[x for x in peer_rts if abs(x-float(c.rt))>0.045 and t[0]<x<t[-1]]
        bound=_boundary(t,mono,float(c.rt),float(c.peak_start_rt),float(c.peak_end_rt),neighbors)
        if bound is None:
            # A correctly placed high valley still needs an endpoint-anchored
            # baseline; otherwise the GUI draws a vertical drop to zero.
            l=int(np.argmin(abs(t-float(c.peak_start_rt))))
            r=int(np.argmin(abs(t-float(c.peak_end_rt))))
            other_features=[o for o in peers if abs(o.rt-c.rt)>.045 and t[l]<o.rt<t[r]]
            overlapping=[dict(rt=float(o.rt),charge=int(o.charge),feature_code=str(o.code)) for o in other_features]
            if not (l<int(np.argmin(abs(t-float(c.rt))))<r):
                reject(state,'uncertain_original_bounds',other_apices=overlapping,detail='apex_outside');continue
            if other_features:
                same=[o for o in other_features if int(o.charge)==int(c.charge)]
                if same:
                    # Retry only a formerly rejected feature, using the actual
                    # shared-charge M signal. Existing accepted peaks are untouched.
                    same_neighbors=[float(o.rt) for o in peers if int(o.charge)==int(c.charge)
                                    and abs(o.rt-c.rt)>.045 and t[0]<o.rt<t[-1]]
                    rescue=_boundary(t,mono,float(c.rt),float(c.peak_start_rt),float(c.peak_end_rt),same_neighbors)
                    if rescue is not None and not any(t[rescue[0]]<o.rt<t[rescue[1]] for o in same):
                        l,r=rescue;bound=rescue
                    else:
                        reject(state,'uncertain_original_bounds',other_apices=overlapping,detail='same_charge_no_reliable_valley');continue
                else:
                    own_mz=[float(d['mz']) for d in state['details']]
                    conflicts=[];unverified=[]
                    for o in other_features:
                        if o.volume<=0:continue
                        try:other_details=json.loads(o._quant_ion_details)
                        except (AttributeError,TypeError,ValueError):other_details=None
                        if other_details is None:
                            unverified.append(dict(rt=float(o.rt),charge=int(o.charge)));continue
                        for mz1 in own_mz:
                            for d in other_details:
                                mz2=float(d['mz'])
                                if abs(mz1-mz2)<=min(mz1,mz2)*ppm*1e-6:
                                    conflicts.append(dict(rt=float(o.rt),charge=int(o.charge),mz=mz1));break
                    if conflicts or unverified:
                        reject(state,'uncertain_original_bounds',other_apices=overlapping,
                               detail='shared_or_unverified_selected_ions',conflicts=conflicts,unverified=unverified)
                        continue
                    # Different charge is not itself an overlapping ion. Keep
                    # the original bounds and apply the already-validated model.
        else:l,r=bound
        if any(abs(other_rt-float(c.rt))>.045 and float(t[l])<other_end-1e-9 and other_start<float(t[r])-1e-9
               for other_rt,other_start,other_end,other_reason in original_intervals[(c.code,c.charge)]
               if not resolved or other_reason not in PEAK_SUPPORT_REASONS):
            reject(state,'overlap_with_original_neighbor');continue
        sm=gaussian_filter1d(mono,1.0)
        low=sm[sm<=np.quantile(sm,.25)]
        noise=1.4826*float(np.median(abs(low-np.median(low)))) if len(low) else 0.
        factor,model,evidence=shape(t,sm,l,r,noise,mono)
        new_area=area(t,mono,l,r,factor)
        bg=.65 if getattr(c,'quant_mode','') in ('retained_precision_high_mass_bias','precision_v058') else .45
        replay=0.;new_volume=0.;ion_replay=[]
        original_window=(t>=state['old_lo'])&(t<=state['old_hi'])
        for d,raw in zip(state['details'],state['values'][1:]):
            # Reuse the original extractor's background window even when the
            # evidence search extends beyond it.
            y=np.maximum(np.asarray(raw,float)-bg*np.quantile(np.asarray(raw)[original_window],.05),0.)
            il=int(np.searchsorted(t,float(d['rt_start']),'left'))
            ir=int(np.searchsorted(t,float(d['rt_end']),'right'))-1
            contribution=float(np.trapezoid(y[il:ir+1],t[il:ir+1]*60.)) if ir>il else 0.
            replay += contribution
            ion_replay.append(dict(mz=d.get('mz'),rt_start=d.get('rt_start'),rt_end=d.get('rt_end'),replay=contribution))
            new_volume += area(t,y,l,r,factor)
        if not np.isclose(replay,float(c.volume),rtol=1e-8,atol=1e-5):
            from .quantitation import retained_precision_eligible
            recovered=(_tracked_volume_replay(mzml_path,state,t,l,r,factor,spacing_mz,spacing_ppm)
                       if retained_precision_eligible(vars(c),ppm) else None)
            if recovered is not None and np.isclose(recovered[0],float(c.volume),rtol=1e-8,atol=1e-5):
                replay,new_volume=recovered
                evidence={**evidence,'volume_replay_mode':'original_precision_tracked'}
            else:
                reject(state,'volume_replay_mismatch',expected_volume=float(c.volume),replayed_volume=replay,
                       tracked_replay=None if recovered is None else recovered[0],ion_replay=ion_replay);continue
        if not (np.isfinite(new_volume) and np.isfinite(new_area) and new_volume>0 and new_area>0):
            reject(state,'invalid_integral',new_area=new_area,new_volume=new_volume,
                   mono_apex=float(mono[int(np.argmin(abs(t-float(c.rt))))]),ion_replay=ion_replay)
            continue
        old=(float(c.peak_start_rt),float(c.peak_end_rt),float(c.peak_area),float(c.volume))
        c.peak_start_rt=float(t[l]);c.peak_end_rt=float(t[r]);c.peak_area=new_area;c.volume=new_volume
        intervals=original_intervals[(c.code,c.charge)]
        for pos,(other_rt,old_s,old_e,reason) in enumerate(intervals):
            if abs(other_rt-float(c.rt))<1e-10 and abs(old_s-old[0])<1e-10 and abs(old_e-old[1])<1e-10:
                intervals[pos]=(other_rt,c.peak_start_rt,c.peak_end_rt,reason);break
        accepted.append(dict(index=state['index'],code=c.code,charge=c.charge,rt=c.rt,
                             boundary_changed=bool(bound is not None),
                             start_scan_index=l,end_scan_index=r,
                             final_rt_start=c.peak_start_rt,final_rt_end=c.peak_end_rt,
                             old_rt_start=old[0],old_rt_end=old[1],old_peak_area=old[2],old_volume=old[3],
                             baseline_start=float(t[l]),baseline_end=float(t[r]),baseline_model=model,
                             baseline_knots_rt=t[l:r+1].tolist(),baseline_factor=factor.tolist(),
                             baseline_mono_curve=baseline(t,mono,l,r,factor).tolist(),
                             model_evidence=evidence))
    (directory/'final_boundaries.json').write_text(json.dumps(dict(changed=accepted,rejected=dict(reasons),rejected_rows=rejected_rows),ensure_ascii=False),encoding='utf8')
    return accepted
