"""Allocate actual shared native source points without re-extracting survivors."""
import json,re
import numpy as np
from .extraction import extract_tracked_intensities
PROTON=1.007276466621
C13=1.00335483507
_OBSERVER=None
_REFERENCE_OBSERVER=None
_RECEIPTS=set()
_GENERATION=0
_GUARD_OBSERVER=None
_WITHHELD={}

def configure_observer(callback=None):
    global _OBSERVER
    _OBSERVER=callback

def configure_reference_observer(callback=None):
    global _REFERENCE_OBSERVER
    _REFERENCE_OBSERVER=callback

def record_reference(features,results):
    if _REFERENCE_OBSERVER is not None:_REFERENCE_OBSERVER(features,results)

def begin_allocation():
    global _RECEIPTS,_GENERATION,_WITHHELD
    _RECEIPTS=set();_GENERATION+=1;_WITHHELD={}

def allocation_generation():return _GENERATION

def receipts():return set(_RECEIPTS)

def withheld_samples(feature):return len(_WITHHELD.get(feature_key(feature),set()))

def configure_guard_observer(callback=None):
    global _GUARD_OBSERVER
    _GUARD_OBSERVER=callback

def record_guard(info):
    if _GUARD_OBSERVER is not None:_GUARD_OBSERVER(info)

def plans(feature):
    value=feature.get('near_mass_exclude_ions','[]')
    return json.loads(value) if isinstance(value,str) else value or []

def feature_key(f):return str(f['code'])+'|z'+str(int(f['charge']))+'|'+format(float(f['rt']),'.9f')

def _context_key(ctx,f):
    # The feature dictionaries in an allocation context remain the same objects
    # for that pass. Cache only their already computed, immutable identity key.
    key=ctx['key_by_id'].get(id(f))
    return key if key is not None else feature_key(f)

def context(features,precision=False,charges=(1,2,3),spacing_mz=.0015,spacing_ppm=15.):
    lookup={feature_key(f):f for f in features};by_code={}
    for f in features:
        if f.get('glycan_quant_role')!='charge_member':by_code.setdefault(str(f['code']),[]).append(f)
    ctx=dict(lookup=lookup,by_code=by_code,precision=precision,charges=tuple(charges),spacing_mz=spacing_mz,spacing_ppm=spacing_ppm,
             key_by_id={id(f):feature_key(f) for f in features})
    physical=[f for f in features if f.get('glycan_quant_role')!='charge_member']
    ids={feature_key(f):i for i,f in enumerate(physical)};parents=list(range(len(physical)))
    def root(i):
        while parents[i]!=i:parents[i]=parents[parents[i]];i=parents[i]
        return i
    for i,f in enumerate(physical):
        for entry in plans(f):
            other=_other(entry,f,ctx)
            if other is None:continue
            j=ids.get(feature_key(other))
            if j is not None:
                x,y=root(i),root(j)
                if x!=y:parents[max(x,y)]=min(x,y)
    groups={}
    for i,f in enumerate(physical):groups.setdefault(root(i),[]).append(f)
    ctx['members']={feature_key(f):groups[root(i)] for i,f in enumerate(physical)}
    ctx['group_keys']={key:tuple(ctx['key_by_id'][id(member)] for member in group)
                       for key,group in ctx['members'].items()}
    # Intern equal immutable group tuples once per allocation pass. Hashing
    # a large tuple of feature strings on every centroid query is redundant.
    tokens={}
    ctx['group_tokens']={key:tokens.setdefault(group,len(tokens))
                         for key,group in ctx['group_keys'].items()}
    ctx['group_code_counts']={key:len({str(member['code']) for member in group})
                              for key,group in ctx['members'].items()}
    ctx['active_members']={};ctx['compiled_groups']={};ctx['active_windows']={}
    ctx['cache']={};ctx['ions']={};ctx['source_mass']={};ctx['shift_parents']={}
    for f in physical:
        ctx['shift_parents'][feature_key(f)]=[(feature_key(parent),int(entry['shift']),int(entry['charge']))
            for entry in plans(f) if int(entry.get('shift',0))>0
            for parent in [_other(entry,f,ctx)] if parent is not None]
        anchored=[float(e['own_observed_mass']) for e in plans(f) if str(e.get('own_mass_source','')).startswith('resolved')]
        if not anchored:anchored=[float(e['own_observed_mass']) for e in plans(f) if e.get('own_mass_source')=='theoretical_calibrated']
        fallback=int(f['charge'])*(float(f['observed_mz'])-PROTON)
        ctx['source_mass'][feature_key(f)]=float(np.median(anchored)) if anchored else fallback
        value=f.get('_ownership_native_ions')
        ctx['ions'][feature_key(f)]=None if value is None else {(int(z),int(k)) for z,k in re.findall(r'z(\d+):iso(\d+)@',str(value))}
    return ctx

def _other(entry,f,ctx):
    if ctx is None:return None
    key=entry.get('parent_feature_key');g=ctx['lookup'].get(key)
    if g is not None and g.get('glycan_quant_role')=='charge_member':g=ctx['lookup'].get(g.get('glycan_quant_owner'))
    if g is None and key is None:
        candidates=ctx['by_code'].get(str(entry['parent_code']),[])
        g=min(candidates,key=lambda r:abs(float(r['rt'])-float(f['rt']))) if candidates else None
    return g

from .extraction import _window_bounds

def _indices(mz,y,target,ppm,mode,tracked=False,spacing_mz=.0015,spacing_ppm=15.,observed=None):
    if tracked:
        if observed is None:
            val,obs=extract_tracked_intensities(mz,y,[target],spacing_mz,spacing_ppm,return_mz=True)
            observed=float(obs[0]) if val[0]>0 else np.nan
        if not np.isfinite(observed):return np.array([],dtype=int)
        pos=int(np.searchsorted(mz,observed));candidates=[p for p in (pos-1,pos) if 0<=p<len(mz)]
        if not candidates:return np.array([],dtype=int)
        p=min(candidates,key=lambda p:abs(float(mz[p])-observed))
        return np.array([p],dtype=int) if mz[p]==observed and y[p]>0 else np.array([],dtype=int)
    lower, upper = _window_bounds(target, ppm)
    a = mz.searchsorted(lower, 'left')
    b = mz.searchsorted(upper, 'right')
    if a == b:
        return np.empty(0, dtype=int)
    ids=np.arange(a,b);ids=ids[y[ids]>0]
    if mode=='strongest' and len(ids):ids=ids[[int(np.argmax(y[ids]))]]
    return ids

def _leading(mz,y,mono,ppm,z,spacing_mz,spacing_ppm):
    ids=_indices(mz,y,mono,ppm,'centroid_sum')
    if not len(ids):return (0,0)
    p=int(ids[np.argmin(abs(mz[ids]-mono))]);ids1=_indices(mz,y,mono+C13/z,ppm,'centroid_sum')
    if not len(ids1):return (0,1)
    q=int(ids1[np.argmin(abs(mz[ids1]-(mz[p]+C13/z)))]);tol=spacing_mz+mono*spacing_ppm*1e-6
    return (int(p!=q and abs((mz[q]-mz[p])-C13/z)<=tol),1)

def _global_owner(ctx,f,time,mz,y,point,z,ppm,mode,scan_id=None):
    fkey=_context_key(ctx,f)
    members=ctx['members'].get(fkey,[f]);group=ctx['group_keys'].get(fkey)
    if group is None:group=tuple(_context_key(ctx,g) for g in members)
    token=ctx['group_tokens'].get(fkey,group)
    key=(token,scan_id if scan_id is not None else float(time),int(point),int(z),float(ppm),mode)
    if key in ctx['cache']:return ctx['cache'][key]
    # Native eligibility and m/z anchors are immutable within this context.
    # Every point still evaluates actual source membership and current bans.
    active_key=(token,scan_id if scan_id is not None else float(time),int(z))
    active=ctx['active_members'].get(active_key)
    if active is None:
        compiled=ctx['compiled_groups'].get(token)
        if compiled is None:
            rows=[];lower=[];upper=[]
            for g in members:
                if not g.get('_ownership_native_positive',True):continue
                lo=float(g.get('_ownership_native_start',g['peak_start_rt']));hi=float(g.get('_ownership_native_end',g['peak_end_rt']))
                if not np.isfinite(lo) or not np.isfinite(hi):continue
                gkey=_context_key(ctx,g)
                rows.append((g,int(g['charge'])*(float(g['observed_mz'])-PROTON),
                             int(g['charge'])*(float(g['theoretical_mz'])-PROTON),
                             ctx['source_mass'][gkey],ctx['ions'].get(gkey),bool(g.get('_ownership_tracked',ctx['precision']))))
                lower.append(lo);upper.append(hi)
            compiled=(rows,np.asarray(lower),np.asarray(upper));ctx['compiled_groups'][token]=compiled
        rows,lower,upper=compiled
        window_key=active_key[:2]
        selected=ctx['active_windows'].get(window_key)
        if selected is None:
            selected=np.flatnonzero((lower<=time)&(time<=upper))
            if len(ctx['active_windows'])>100000:ctx['active_windows'].clear()
            ctx['active_windows'][window_key]=selected
        active=[]
        for index in selected:
            g,neutral,nominal_mass,source_mass,allowed,tracked=rows[int(index)]
            active.append((g,neutral/z+PROTON,nominal_mass/z+PROTON,source_mass/z+PROTON,allowed,tracked))
        if len(ctx['active_members'])>100000:ctx['active_members'].clear()
        ctx['active_members'][active_key]=active
    claims=[]
    for g,mono,nominal,source_base,allowed,tracked in active:
        isotope=int(round((float(mz[point])-mono)*z/C13))
        if isotope<0 or (allowed is not None and (z,isotope) not in allowed):continue
        target=mono+isotope*C13/z
        ids=_indices(mz,y,target,ppm,mode,tracked,ctx['spacing_mz'],ctx['spacing_ppm'])
        if point not in ids:continue
        # An unresolved M must not be used to shift every later channel.
        # Independent M+k or another charge supplies the measured anchor.
        source_goal=source_base+isotope*C13/z
        best=int(ids[np.argmin(abs(mz[ids]-source_goal))])
        support=_leading(mz,y,nominal,ppm,z,ctx['spacing_mz'],ctx['spacing_ppm'])
        claims.append(dict(f=g,k=isotope,target=target,best=best,support=support,distance=abs(float(mz[point])-float(mz[best]))))
    # The same compound's adjacent peaks keep the original native boundaries.
    # Only different compounds compete for an individual source centroid.
    by_code={}
    for claim in claims:
        code=str(claim['f']['code']);current=by_code.get(code)
        if current is None or abs(time-float(claim['f']['rt']))<abs(time-float(current['f']['rt'])):by_code[code]=claim
    claims=list(by_code.values())
    # The pre-existing shifted-isotope plan identifies B M+k as A M+k+shift.
    # When both hypotheses select the SAME native centroid, its supported
    # parent envelope owns it. A distinct B centroid remains B's own signal.
    from .fuc_neuac_priority import preference
    preferred=[]
    for claim in claims:
        for parent_key,shift,charge in ctx['shift_parents'].get(_context_key(ctx,claim['f']),()):
            if int(charge)!=int(z):continue
            for parent_claim in claims:
                paired=bool(claim['f'].get('near_mass_fuc_rule','') and preference(claim['f'],parent_claim['f']) is not None)
                if paired:continue  # unresolved 2-Fuc is not automatically the lighter envelope's isotope
                if (_context_key(ctx,parent_claim['f'])==parent_key and parent_claim['k']==claim['k']+shift
                    and parent_claim['best']==claim['best']==int(point) and parent_claim['support'][0]
                    and (float(time),int(z),int(parent_claim['k'])) not in parent_claim['f'].get('_ownership_banned',set())):
                    preferred.append(parent_claim)
    if len({_context_key(ctx,c['f']) for c in preferred})==1:
        answer=(preferred[0],'confirmed_shifted_parent_source',len(claims))
        ctx['cache'][key]=answer
        return answer
    # A point is resolved only when exactly one compound selects that actual
    # centroid. A third distinct peak must not make two other unresolved
    # hypotheses look resolved by transitivity.
    best_claims=[c for c in claims if c['best']==int(point)]
    resolved=len(best_claims)==1
    candidates=best_claims if best_claims else claims
    def rank(c):
        tail=(-min(100.,max(0.,float(c['f'].get('score_physics_total',0.)),float(c['f'].get('score_model_total',0.)))),str(c['f']['code']))
        return (c['distance'],tuple(-x for x in c['support']))+tail if resolved else (tuple(-x for x in c['support']),c['distance'])+tail
    # Resolved contamination stays with its measured centroid owner even when
    # the original integrator later treats that owner's tail as background.
    # Only unresolved sharing requires a demonstrably integrating recipient.
    eligible=candidates if resolved else [c for c in candidates if (float(time),int(z),int(c['k'])) not in c['f'].get('_ownership_banned',set())]
    # Only unresolved sharing with equal current-scan support uses Fuc
    # preference. Distinct centroids and stronger measured support win first.
    fuc_applied=False
    if not resolved:
        losers=set()
        for a in eligible:
            for b in eligible:
                if (a['support']==b['support'] and a['best']==b['best']==int(point)
                    and a['f'].get('near_mass_fuc_rule','') and preference(a['f'],b['f']) is True):
                    losers.add(_context_key(ctx,b['f']))
        fuc_applied=bool(losers)
        eligible=[c for c in eligible if _context_key(ctx,c['f']) not in losers]
    winner=min(eligible,key=rank) if eligible else None
    reason='resolved_distinct_centroid_source' if resolved else 'unresolved_shared_current_scan_support_and_mass_fit'
    if fuc_applied:reason='unresolved_2Fuc_priority_equal_scan_support'
    if winner is None and len(claims)>1:reason='unresolved_shared_no_integrating_recipient'
    answer=(winner,reason,len(claims))
    if len(ctx['cache'])>100000:ctx['cache'].clear()
    ctx['cache'][key]=answer
    return answer

def _global_reserve(feature,time,mz,y,targets,values,ppm,mode,observed_mz,ctx,scan_id=None):
    output=np.asarray(values,float).copy();members=ctx['members'].get(_context_key(ctx,feature),[])
    code_count=ctx['group_code_counts'].get(_context_key(ctx,feature))
    if code_count is None:code_count=len({str(g['code']) for g in members})
    if code_count<2:return output
    for j,(z,k,target) in enumerate(targets):
        if output[j]<=0:continue
        obs=float(observed_mz[j]) if observed_mz is not None else None
        ids=_indices(mz,y,target,ppm,mode,observed_mz is not None,ctx['spacing_mz'],ctx['spacing_ppm'],obs)
        blocked=[];proofs=[]
        for point in ids:
            winner,reason,count=_global_owner(ctx,feature,time,mz,y,int(point),int(z),ppm,mode,scan_id)
            if winner is None:
                if count>1:
                    _WITHHELD.setdefault(_context_key(ctx,feature),set()).add((float(time),int(z),int(k),float(target),int(point)))
                    blocked.append(int(point));proofs.append(dict(source=int(point),mz=float(mz[point]),other_code='',other_key=None,other_isotope=None,reason=reason,claim_count=count))
                continue
            if str(winner['f']['code'])==str(feature['code']):continue
            if reason!='resolved_distinct_centroid_source':_RECEIPTS.add((_context_key(ctx,winner['f']),float(time),int(z),int(winner['k'])))
            blocked.append(int(point));proofs.append(dict(source=int(point),mz=float(mz[point]),other_code=str(winner['f']['code']),other_key=_context_key(ctx,winner['f']),other_isotope=winner['k'],reason=reason,claim_count=count))
        if not blocked:continue
        if observed_mz is not None:output[j]=0.
        elif mode=='strongest':
            a=np.searchsorted(mz,np.nextafter(target*(1-ppm*1e-6),-np.inf),'left');b=np.searchsorted(mz,np.nextafter(target*(1+ppm*1e-6),np.inf),'right');remaining=[p for p in range(a,b) if p not in blocked];output[j]=min(output[j],float(np.max(y[remaining],initial=0.)))
        else:output[j]=max(0.,output[j]-float(np.sum(y[blocked],dtype=float)))
        if _OBSERVER is not None and output[j]!=values[j]:_OBSERVER(feature,float(time),targets[j],float(values[j]),float(output[j]),proofs,observed_mz is not None)
    return output

def reserve(feature,time,mz,intensity,targets,values,ppm,mode,observed_mz=None,ownership_context=None,scan_id=None):
    if ownership_context is not None:
        return _global_reserve(feature,time,np.asarray(mz),np.asarray(intensity),targets,values,ppm,mode,observed_mz,ownership_context,scan_id)
    entries=plans(feature)
    if not entries:return values
    output=np.asarray(values,float).copy();mz=np.asarray(mz);intensity=np.asarray(intensity);ctx=ownership_context;blocked={};proofs={};own_cache={}
    own_neutral=int(feature['charge'])*(float(feature['theoretical_mz'])-PROTON)
    for entry in entries:
        if not entry['rt_start']<=time<=entry['rt_end']:continue
        z=int(entry['charge']);shift=int(entry['shift']);g=_other(entry,feature,ctx)
        if ctx is not None:
            if g is None or g.get('glycan_quant_role')=='charge_member' or z not in ctx['charges']:continue
            other_tracked=bool(g.get('_ownership_tracked',ctx['precision']));margin=.7 if other_tracked else .45
            if not min(float(g['peak_start_rt']),float(g['rt']))-margin<=time<=max(float(g['peak_end_rt']),float(g['rt']))+margin:continue
            parent_nominal=int(g['charge'])*(float(g['theoretical_mz'])-PROTON);parent_quant=int(g['charge'])*(float(g['observed_mz'])-PROTON)
        else:
            other_tracked=False;parent_nominal=float(entry['parent_mass']);parent_quant=float(entry.get('parent_quant_mass',entry.get('parent_observed_mass',parent_nominal)))
        spacing_mz=float(entry.get('spacing_tolerance_mz',ctx['spacing_mz'] if ctx else .0015));spacing_ppm=float(entry.get('spacing_tolerance_ppm',ctx['spacing_ppm'] if ctx else 15.))
        own_declared=float(entry.get('own_observed_mass',own_neutral));parent_declared=float(entry.get('parent_observed_mass',parent_nominal))
        if entry.get('own_mass_source') is None and abs(own_declared-parent_declared-shift*C13)<1e-7:own_declared=own_neutral*parent_declared/parent_nominal
        own_leading=_leading(mz,intensity,own_neutral/z+PROTON,ppm,z,spacing_mz,spacing_ppm);other_leading=_leading(mz,intensity,parent_nominal/z+PROTON,ppm,z,spacing_mz,spacing_ppm)
        for j,(charge,k,target) in enumerate(targets):
            other_k=int(k)+shift
            if int(charge)!=z or other_k<0 or output[j]<=0:continue
            if j not in own_cache:
                obs=float(observed_mz[j]) if observed_mz is not None else None
                own_cache[j]=_indices(mz,intensity,target,ppm,mode,observed_mz is not None,spacing_mz,spacing_ppm,obs)
            own_ids=own_cache[j]
            if not len(own_ids):continue
            other_target=parent_quant/z+PROTON+other_k*C13/z
            other_ids=_indices(mz,intensity,other_target,ppm,mode,other_tracked,spacing_mz,spacing_ppm)
            common=np.intersect1d(own_ids,other_ids,assume_unique=True)
            if not len(common):continue
            own_goal=own_declared/z+PROTON+int(k)*C13/z;other_goal=parent_declared/z+PROTON+other_k*C13/z
            own_peak=int(own_ids[np.argmin(abs(mz[own_ids]-own_goal))]);other_peak=int(other_ids[np.argmin(abs(mz[other_ids]-other_goal))]);resolved=own_peak!=other_peak
            for point in common:
                point=int(point);d_own=abs(float(mz[point])-own_goal);d_other=abs(float(mz[point])-other_goal)
                if resolved:
                    loses=d_other<d_own-1e-9 or (abs(d_other-d_own)<=1e-9 and entry.get('prefer_other_on_tie',False));reason='resolved_centroid_mass_fit'
                elif own_leading!=other_leading:
                    loses=other_leading>own_leading;reason='current_scan_leading_envelope'
                else:
                    loses=d_other<d_own-1e-9 or (abs(d_other-d_own)<=1e-9 and entry.get('prefer_other_on_tie',False));reason='unresolved_shared_mass_fit_or_tie'
                if loses:
                    blocked.setdefault(j,set()).add(point);proofs.setdefault(j,[]).append(dict(source=point,mz=float(mz[point]),other_code=str(entry['parent_code']),other_key=feature_key(g) if g is not None else entry.get('parent_feature_key'),other_isotope=other_k,reason=reason,own_leading=own_leading,other_leading=other_leading))
    for j,ids in blocked.items():
        if observed_mz is not None:output[j]=0.
        elif mode=='strongest':
            target=targets[j][2];a=np.searchsorted(mz,np.nextafter(target*(1-ppm*1e-6),-np.inf),'left');b=np.searchsorted(mz,np.nextafter(target*(1+ppm*1e-6),np.inf),'right');remaining=[p for p in range(a,b) if p not in ids];output[j]=min(output[j],float(np.max(intensity[remaining],initial=0.)))
        else:output[j]=max(0.,output[j]-float(np.sum(intensity[list(ids)],dtype=float)))
        if _OBSERVER is not None and output[j]!=values[j]:_OBSERVER(feature,float(time),targets[j],float(values[j]),float(output[j]),proofs[j],observed_mz is not None)
    return output

def apply_states(features,state,scans,ppm,mode,mz_min=None,mz_max=None):
    times=np.asarray([s[0] for s in scans]);chs=sorted({int(z) for s in state for z,k,m in s['targets']});ctx=context(features,precision=any(np.asarray(s.get('vobs',[])).shape==np.asarray(s['vys']).shape for s in state if len(s['rt'])),charges=chs)
    for feature,s in zip(features,state):
        if not plans(feature) or not len(s['rt']):continue
        ys=np.asarray(s['ys'],float).copy();vys=np.asarray(s['vys'],float).copy();observed=np.asarray(s.get('vobs',[]),float);tracked=observed.shape==vys.shape
        for pos,t in enumerate(s['rt']):
            k=int(np.argmin(abs(times-t)));_,mz,y=scans[k];a=0 if mz_min is None else np.searchsorted(mz,mz_min);b=len(mz) if mz_max is None else np.searchsorted(mz,mz_max,'right');mz=mz[a:b];y=y[a:b]
            ys[:,pos]=reserve(feature,t,mz,y,s['targets'],ys[:,pos],ppm,mode,ownership_context=ctx,scan_id=k)
            vys[:,pos]=reserve(feature,t,mz,y,s['volume_targets'],vys[:,pos],ppm,mode,observed[:,pos] if tracked else None,ctx,scan_id=k)
            if tracked:observed[:,pos]=np.where(vys[:,pos]>0,observed[:,pos],np.nan)
        s['ys']=ys;s['vys']=vys
        if tracked:s['vobs']=observed
