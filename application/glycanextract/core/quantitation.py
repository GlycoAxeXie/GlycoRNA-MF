"""Generic MS1 molecular-feature quantitation used by GlycanExtract v0.53.
No CEF/MS2 input is used. Associated +H charge/isotope ions are inferred from
co-elution with the detected molecular feature.
"""
from __future__ import annotations
import numpy as np
from .mzml import iter_ms1
from .extraction import extract_window, validate_mode
from .feature_volume import integrate_feature
PROTON=1.007276466621
C13=1.00335483507

def _corr(a,b):
    a=np.asarray(a,float); b=np.asarray(b,float)
    ok=np.isfinite(a)&np.isfinite(b)
    if ok.sum()<4 or np.std(a[ok])<=0 or np.std(b[ok])<=0:return 0.0
    return float(np.corrcoef(a[ok],b[ok])[0,1])

def _smooth(y):
    y=np.asarray(y,float)
    if len(y)<3:return y.copy()
    z=y.copy(); z[1:-1]=(y[:-2]+2*y[1:-1]+y[2:])/4.0; return z

def _targets(feature,max_isotope=8,measured=False,charges=(1,2,3)):
    z0=max(1,int(feature.get('charge',1))); tmz=float(feature.get('observed_mz') if measured else feature.get('theoretical_mz',feature.get('observed_mz')))
    neutral=z0*tmz-z0*PROTON
    out=[]
    for z in charges:
        mono=(neutral+z*PROTON)/z
        for k in range(max_isotope+1): out.append((z,k,mono+k*C13/z))
    return out

def _quantify_baseline(mzml_path, features, ppm=10.0, max_isotope=8, extraction_mode='centroid_sum', charges=(1,2,3), rt_min=None, rt_max=None, mz_min=None, mz_max=None, spacing_tolerance_mz=.0015, spacing_tolerance_ppm=15.):
    """Quantify raw centroid signal using configured charge states and M through M+max_isotope.

    Volume uses observed mass, isotope rescue, per-ion background subtraction
    and shared raw isotope support clipped at local valleys. Height is the strongest associated ion near the apex.
    Peak Area retains the prior monoisotopic precursor-group calculation.
    Experimental v0.55: improved A549 benchmark, but not all features are within 15%.
    """
    validate_mode(extraction_mode)
    charges=tuple(sorted(set(charges)))
    if not charges or any(z not in (1,2,3) for z in charges):
        raise ValueError('Allowed charges must be a nonempty subset of (1,2,3)')
    feats=[dict(f) for f in features]
    feature_rts=np.asarray([float(f['rt']) for f in feats],float)
    rt_order=np.argsort(feature_rts,kind='stable')
    sorted_rts=feature_rts[rt_order]
    def nearby(rt):
        left=np.searchsorted(sorted_rts,rt-.15,'left')
        right=np.searchsorted(sorted_rts,rt+.15,'right')
        # Keep the original feature order for deterministic tie/ownership logic.
        return np.sort(rt_order[left:right])
    if any(int(f.get('charge',1)) not in charges for f in feats):
        raise ValueError('A feature representative charge is outside the allowed charges')
    state=[]
    for f in feats:
        # wide enough to establish boundaries independently of the detector's exact edges
        center=float(f['rt']); lo=float(f.get('peak_start_rt',center-.5)); hi=float(f.get('peak_end_rt',center+.5))
        margin=.45; winlo=min(lo,center)-margin; winhi=max(hi,center)+margin
        # Keep charge members as competition evidence, without extracting/integrating them again.
        if f.get('glycan_quant_role')=='charge_member':winlo=float('inf');winhi=float('-inf')
        tg=_targets(f,max_isotope,charges=charges);vtg=_targets(f,max_isotope,measured=True,charges=charges); state.append({'targets':tg,'volume_targets':vtg,'rt':[],'ys':[[] for _ in tg],'vys':[[] for _ in vtg],'lo':winlo,'hi':winhi})
    window_lo=np.asarray([s['lo'] for s in state],float)
    window_hi=np.asarray([s['hi'] for s in state],float)
    for rt,mz,inten in iter_ms1(mzml_path):
        if rt_min is not None and rt<rt_min:continue
        if rt_max is not None and rt>rt_max:continue
        a=0 if mz_min is None else np.searchsorted(mz,mz_min);b=len(mz) if mz_max is None else np.searchsorted(mz,mz_max,'right');mz=mz[a:b];inten=inten[a:b]
        for index in np.flatnonzero((window_lo<=rt)&(rt<=window_hi)):
            s=state[int(index)]
            s['rt'].append(float(rt))
            for j,(_,_,x) in enumerate(s['targets']):
                value,_=extract_window(mz,inten,x,ppm,extraction_mode)
                s['ys'][j].append(value)
            for j,(_,_,x) in enumerate(s['volume_targets']):
                value,_=extract_window(mz,inten,x,ppm,extraction_mode)
                s['vys'][j].append(value)
    if any(f.get('near_mass_exclude_ions','[]')!='[]' for f in feats):
        from .near_mass_ownership import apply_states
        ownership_scans=[s for s in iter_ms1(mzml_path) if (rt_min is None or s[0]>=rt_min) and (rt_max is None or s[0]<=rt_max)]
        apply_states(feats,state,ownership_scans,ppm,extraction_mode,mz_min,mz_max)
    results=[]
    area_profiles=[]
    for f,s in zip(feats,state):
        rt=np.asarray(s['rt'],float); A=np.asarray(s['ys'],float)
        if len(rt)<3 or A.size==0:
            area_profiles.append((np.array([]),np.array([]),0,0));results.append({'volume':0.,'peak_area':0.,'quant_height':0.,'relative_abundance_pct':0.,'quant_rt_start':np.nan,'quant_rt_end':np.nan,'quant_apex_rt':float(f['rt']),'quant_ion_count':0,'quant_ions':''});continue
        z0=int(f.get('charge',1)); rep=next((j for j,(z,k,x) in enumerate(s['targets']) if z==z0 and k==0),0)
        ref=_smooth(A[rep]); p=int(np.argmin(abs(rt-float(f['rt'])))); # locate local apex near detected RT
        q0=max(0,p-3); q1=min(len(rt),p+4); p=q0+int(np.argmax(ref[q0:q1]))
        # Peak Area v0.84: SINGLE representative-charge M (isotope 0) XIC.
        # Never sum other charges or M+1/M+2 here. Molecular Feature Volume
        # below retains its independent all-charge/all-isotope calculation.
        # Use native, unsmoothed intensity for area; smoothing only locates bounds.
        reptrace=A[rep].copy()
        repsm=_smooth(reptrace)
        ap=max(0,p-2)+int(np.argmax(repsm[max(0,p-2):min(len(repsm),p+3)]))
        apk=max(float(repsm[ap]),1.0)
        al=ar=ap
        while al>0 and repsm[al-1]>apk*.15:
            if al<ap-1 and repsm[al-1]>repsm[al]*1.8: break
            al-=1
        while ar<len(repsm)-1 and repsm[ar+1]>apk*.15:
            if ar>ap+1 and repsm[ar+1]>repsm[ar]*1.8: break
            ar+=1
        al=max(0,min(al,ap-1)); ar=min(len(rt)-1,max(ar,ap+1))
        if ar>al:
            ay=reptrace[al:ar+1].copy()
            ay=np.maximum(ay-float(np.min(ay)),0.0)
            area=float(np.trapezoid(ay,rt[al:ar+1]*60.0))
        else: area=0.
        area_profiles.append((rt,reptrace,al,ar))
        va=np.asarray(s['vys'],float).T
        vt=np.asarray([(1,z,k,x) for z,k,x in s['volume_targets']],float)
        neutral=int(f['charge'])*(float(f['theoretical_mz'])-PROTON)
        # A charge family overlapping a distinct retained feature's representative
        # isotope envelope is reserved to that representative; never use CEFs.
        for gi in nearby(float(f['rt'])):
            g=feats[int(gi)]
            # A non-owning charge hypothesis cannot reserve another feature's ions.
            if g.get('glycan_quant_role')=='charge_member':continue
            if g['library_name']==f['library_name'] or abs(g['rt']-f['rt'])>.15 or int(g['charge'])==int(f['charge']):continue
            gm=int(g['charge'])*(float(g['theoretical_mz'])-PROTON)
            if abs(abs(gm-neutral)-C13)<neutral*ppm*1e-6:
                va[:,vt[:,1]==int(g['charge'])]=0
        from .glyconuc_integration_bounds import active
        from functools import partial
        volume_integrator=partial(integrate_feature,glyconuc_boundary=True) if active.get() else integrate_feature
        v051=volume_integrator(f,rt,va,vt,anchor_ratio=1.5)
        from .zero_anchor_recovery import recover as recover_zero_anchor
        if active.get():
            v051=recover_zero_anchor(f,rt,va,vt,v051,volume_integrator,ignore_m2=True)
        else:
            v051=recover_zero_anchor(f,rt,va,vt,v051,volume_integrator)
        from .identified_isotope_area import profiles
        # This repair changes MS1 Volume bounds only. Preserve the existing
        # independent Peak Area/composition-area path using its legacy bounds.
        from .glyconuc_integration_bounds import active
        area_quant=v051
        if active.get():
            token=active.set(False)
            try:
                area_quant=integrate_feature(f,rt,va,vt,anchor_ratio=1.5)
                area_quant=recover_zero_anchor(f,rt,va,vt,area_quant,integrate_feature)
            finally:
                active.reset(token)
        area_profiles[-1]=profiles(s,rt,area_quant,z0,va)
        results.append({**v051,'peak_area':area})
    total=sum(max(0.,r['volume']) for r in results) or 1.
    for r in results:r['relative_abundance_pct']=100.*max(0.,r['volume'])/total
    sums={}
    for f,r in zip(feats,results):sums[f['code']]=sums.get(f['code'],0.)+max(0.,r['volume'])
    for f,r in zip(feats,results):
        r['summed_glycan_volume']=sums[f['code']]; r['summed_glycan_relative_pct']=100.*sums[f['code']]/total
    from .composition_area import assign_composition_areas
    assign_composition_areas(feats,results,area_profiles)
    from .isomer_abundance import assign_isomer_relative_abundance
    assign_isomer_relative_abundance(feats, results)
    return results


def retained_precision_eligible(f, ppm=10.):
    """A549-tuned guard for existing v0.58 rules; requires independent transfer validation.
    High precursor mass bias, a strong envelope, and a broad chromatographic
    support window identify profiles vulnerable to narrow ppm clipping.
    Neither MassHunter volumes nor composition/RT identities enter this guard.
    """
    from .glyconuc_integration_bounds import active
    # The old envelope cosine includes M+2. It must not switch the Volume
    # extraction policy in Glyco-nucleoside; the reported score is untouched.
    return (int(f.get('charge',1))==3 and abs(float(f.get('ppm',0)))>=.6*ppm
            and (active.get() or float(f.get('isotope_cosine',0))>=.99)
            and float(f.get('peak_end_rt',f['rt']))-float(f.get('peak_start_rt',f['rt']))>=1.)

def _quantify_features_native(mzml_path, features, ppm=10., max_isotope=8,
                      extraction_mode='centroid_sum', charges=(1,2,3),
                      rt_min=None,rt_max=None,mz_min=None,mz_max=None,
                      quant_policy='guarded_v059', spacing_tolerance_mz=.0015, spacing_tolerance_ppm=15.):
    import json
    from .near_isobar import composition_relation, alias_pair
    if not isinstance(max_isotope,int) or not 2 <= max_isotope <= 32:
        raise ValueError("max_isotope must be an integer between 2 and 32")
    if spacing_tolerance_mz < 0 or spacing_tolerance_ppm < 0:
        raise ValueError("Spacing tolerances cannot be negative")
    kwargs=dict(ppm=ppm,max_isotope=max_isotope,extraction_mode=extraction_mode,
                charges=charges,rt_min=rt_min,rt_max=rt_max,mz_min=mz_min,mz_max=mz_max)
    features=[dict(f) for f in features]
    feature_rts=np.asarray([float(f['rt']) for f in features],float)
    rt_order=np.argsort(feature_rts,kind='stable')
    sorted_rts=feature_rts[rt_order]
    def nearby(rt):
        left=np.searchsorted(sorted_rts,rt-.15,'left')
        right=np.searchsorted(sorted_rts,rt+.15,'right')
        return np.sort(rt_order[left:right])
    if quant_policy not in ('guarded_v059', 'restored_v055', 'precision_v058', 'weak_signal_adaptive'):
        raise ValueError('Unknown quant_policy: '+str(quant_policy))
    eligible=([False]*len(features) if quant_policy=='restored_v055' else
              [True]*len(features) if quant_policy=='precision_v058' else
              [(int(f.get('charge',1))>=2 and float(f.get('height',0))<4000.0) for f in features] if quant_policy=='weak_signal_adaptive' else
              [retained_precision_eligible(f,ppm) for f in features])
    # Native extraction provenance for sharing; the integrators are unchanged.
    for feature,use_tracked in zip(features,eligible):feature['_ownership_tracked']=bool(use_tracked)
    results=(_quantify_baseline(mzml_path,features,**kwargs)
             if not all(eligible) else [None]*len(features))
    if any(eligible):
        from .retained_quantitation import quantify_features as retained_quantify
        precision=retained_quantify(mzml_path,features,competition_policy='retained',
                                   volume_mode='precision',spacing_tolerance_mz=spacing_tolerance_mz,
                                   spacing_tolerance_ppm=spacing_tolerance_ppm,**kwargs)
        for i, use in enumerate(eligible):
            if use:results[i]=precision[i]
    for f,r,use in zip(features,results,eligible):
        r['quant_mode']=('precision_v058' if quant_policy=='precision_v058' else
                         'retained_precision_high_mass_bias' if use else 'restored_v055')
        pairs=[]
        for gi in nearby(float(f['rt'])):
            g=features[int(gi)]
            rel=composition_relation(f['library_name'],g['library_name'])
            if rel and abs(f['rt']-g['rt'])<=.15:
                hi,lo=(f,g) if rel['higher']==f['library_name'] else (g,f)
                pairs.append(dict(**rel,other_rt=g['rt'],other_charge=int(g['charge']),
                                  possible_isotope_alias=bool(alias_pair(hi,lo)),
                                  decision='retain_compositions; reserve_competing_associated_charge; audit_shared_centroids'))
        r['near_isobar_evidence']=json.dumps(pairs,separators=(',',':'))
    from .composition_area import assign_composition_areas
    assign_composition_areas(features,results)
    total=sum(max(0.,r['volume']) for r in results) or 1.
    sums={}
    for f,r in zip(features,results):sums[f['code']]=sums.get(f['code'],0.)+max(0.,r['volume'])
    for f,r in zip(features,results):
        r['relative_abundance_pct']=100.*max(0.,r['volume'])/total
        r['summed_glycan_volume']=sums[f['code']]
        r['summed_glycan_relative_pct']=100.*sums[f['code']]/total
    from .isomer_abundance import assign_isomer_relative_abundance
    assign_isomer_relative_abundance(features, results)
    return results


def quantify_features(mzml_path,features,*args,**kwargs):
    """Use native unshared integration only to establish eligible source owners.

    The original integrators run unchanged both times. Sharing cannot send a
    signal to an unassigned, zero-native-Volume or out-of-bound competitor.
    """
    features=[dict(f) for f in features]
    if not any(f.get('near_mass_exclude_ions','[]')!='[]' for f in features):
        return _quantify_features_native(mzml_path,features,*args,**kwargs)
    reference_features=[dict(f,near_mass_exclude_ions='[]') for f in features]
    reference=_quantify_features_native(mzml_path,reference_features,*args,**kwargs)
    from .near_mass_ownership import record_reference
    record_reference(features,reference)
    for f,r in zip(features,reference):
        f['_ownership_native_positive']=float(r.get('volume',0.))>0
        f['_ownership_native_start']=r.get('quant_rt_start',f['peak_start_rt'])
        f['_ownership_native_end']=r.get('quant_rt_end',f['peak_end_rt'])
        f['_ownership_native_ions']=r.get('quant_ions','')
    from .near_mass_ownership import begin_allocation,receipts,feature_key,record_guard,withheld_samples
    import re
    lookup={feature_key(f):f for f in features};iteration=0
    while True:
        iteration+=1;begin_allocation()
        results=_quantify_features_native(mzml_path,features,*args,**kwargs)
        by_key={feature_key(f):r for f,r in zip(features,results)};new_bans=0;invalid=0
        for key,time,z,k in receipts():
            r=by_key[key];ions={(int(a),int(b)) for a,b in re.findall(r'z(\d+):iso(\d+)@',str(r.get('quant_ions','')))}
            if (float(r.get('volume',0.))>0 and r.get('quant_rt_start',float('inf'))<=time<=r.get('quant_rt_end',float('-inf')) and (z,k) in ions):continue
            invalid+=1;f=lookup[key];bans=f.setdefault('_ownership_banned',set());before=len(bans);bans.add((time,z,k));new_bans+=len(bans)-before
        record_guard(dict(iteration=iteration,recipient_source_channels=len(receipts()),invalid_recipient_channels=invalid,new_bans=new_bans))
        if not new_bans:
            for f,r in zip(features,results):
                count=withheld_samples(f)
                unavailable=f.get('_ownership_native_positive',False) and not float(r.get('volume',0.))>0
                r['quant_ownership_guard_iterations']=iteration
                r['quant_ownership_withheld_samples']=count
                r['quant_ownership_review_required']=bool(count or unavailable)
                r['quant_ownership_status']=('unresolved_shared_volume_withheld' if unavailable else 'partial_independent_signal_only' if count else 'native_source_checked')
            return results
