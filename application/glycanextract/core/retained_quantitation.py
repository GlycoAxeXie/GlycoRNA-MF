"""Generic MS1 molecular-feature quantitation used by GlycanExtract v0.53.
No CEF/MS2 input is used. Associated +H charge/isotope ions are inferred from
co-elution with the detected molecular feature.
"""
from __future__ import annotations
import numpy as np
from .mzml import iter_ms1
from .extraction import extract_window, extract_intensities, extract_tracked_intensities, validate_mode
from .retained_feature_volume import integrate_feature
from .precision_volume import integrate_precision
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

def quantify_features(mzml_path, features, ppm=10.0, max_isotope=8, extraction_mode='centroid_sum', charges=(1,2,3), rt_min=None, rt_max=None, mz_min=None, mz_max=None, competition_policy='retained',volume_mode='legacy',spacing_tolerance_mz=.0025,spacing_tolerance_ppm=7.):
    """Quantify raw centroid signal using the requested charge states and isotopes M through configured M+max_isotope.

    Volume uses observed mass, isotope rescue, per-ion background subtraction
    and shared raw isotope support clipped at local valleys. Height is the strongest associated ion near the apex.
    Peak Area retains the prior monoisotopic precursor-group calculation.
    Experimental v0.55: improved A549 benchmark, but not all features are within 15%.
    """
    validate_mode(extraction_mode)
    if volume_mode not in ('legacy','robust','precision'):raise ValueError('Unknown volume mode')
    if competition_policy not in ('retained','coherent'):
        raise ValueError('Unknown competition policy')
    charges=tuple(sorted(set(charges)))
    if not charges or any(z not in (1,2,3) for z in charges):
        raise ValueError('Allowed charges must be a nonempty subset of (1,2,3)')
    feats=[dict(f) for f in features]
    if any(int(f.get('charge',1)) not in charges for f in feats):
        raise ValueError('A feature representative charge is outside the allowed charges')
    state=[]
    for f in feats:
        # wide enough to establish boundaries independently of the detector's exact edges
        center=float(f['rt']); lo=float(f.get('peak_start_rt',center-.5)); hi=float(f.get('peak_end_rt',center+.5))
        margin=.7 if volume_mode in ('robust','precision') else .45; winlo=min(lo,center)-margin; winhi=max(hi,center)+margin
        # Keep charge members as competition evidence, without extracting/integrating them again.
        if f.get('glycan_quant_role')=='charge_member':winlo=float('inf');winhi=float('-inf')
        tg=_targets(f,max_isotope,charges=charges);vtg=_targets(f,max_isotope,measured=True,charges=charges); state.append({'targets':tg,'volume_targets':vtg,'rt':[],'ys':[[] for _ in tg],'vys':[[] for _ in vtg],'vobs':[[] for _ in vtg],'lo':winlo,'hi':winhi})
    window_lo=np.asarray([s['lo'] for s in state],float)
    window_hi=np.asarray([s['hi'] for s in state],float)
    for rt,mz,inten in iter_ms1(mzml_path):
        if rt_min is not None and rt<rt_min:continue
        if rt_max is not None and rt>rt_max:continue
        a=0 if mz_min is None else np.searchsorted(mz,mz_min);b=len(mz) if mz_max is None else np.searchsorted(mz,mz_max,'right');mz=mz[a:b];inten=inten[a:b]
        active=[state[int(i)] for i in np.flatnonzero((window_lo<=rt)&(rt<=window_hi))]
        if not active:continue
        xs=np.array([x for s in active for _,_,x in s['targets']+s['volume_targets']])
        values=extract_intensities(mz,inten,xs,ppm,extraction_mode)
        tracked=observed=None
        if volume_mode in ('robust','precision'):tracked,observed=extract_tracked_intensities(mz,inten,xs,spacing_tolerance_mz,spacing_tolerance_ppm,return_mz=True)
        offset=0
        for s in active:
            s['rt'].append(float(rt))
            for key,target_key in (('ys','targets'),('vys','volume_targets')):
                for j in range(len(s[target_key])):
                    s[key][j].append(tracked[offset] if key=='vys' and tracked is not None else values[offset])
                    if key=='vys' and observed is not None:s['vobs'][j].append(observed[offset])
                    offset+=1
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
        for g in feats:
            # A non-owning charge hypothesis cannot reserve another feature's ions.
            if g.get('glycan_quant_role')=='charge_member':continue
            if competition_policy=='coherent' and not (g.get('score',0)>=65 and g.get('isotope_cosine',0)>=.95 and g.get('isotope_corr_m1',0)>=.8 and g.get('peak_purity',0)>=.3 and g.get('support_scans',0)>=4):continue
            if g['library_name']==f['library_name'] or abs(g['rt']-f['rt'])>.15 or int(g['charge'])==int(f['charge']):continue
            gm=int(g['charge'])*(float(g['theoretical_mz'])-PROTON)
            if abs(abs(gm-neutral)-C13)<neutral*ppm*1e-6:
                va[:,vt[:,1]==int(g['charge'])]=0
        integrator=integrate_precision if volume_mode=='precision' else integrate_feature
        from .glyconuc_integration_bounds import active as glyconuc_active
        from functools import partial
        volume_integrator=partial(integrator,glyconuc_boundary=True) if glyconuc_active.get() else integrator
        integration_options=dict(anchor_ratio=1.5,
            threshold=.02 if competition_policy=='coherent' else .04,
            require_anchor_mono=competition_policy=='coherent',
            envelope_guard=volume_mode in ('robust','precision'),strict_isotopes=volume_mode in ('robust','precision'),
            bg=.65 if volume_mode in ('robust','precision') else .45,corr=.8 if volume_mode in ('robust','precision') else .5,
            apex_tol=1 if volume_mode in ('robust','precision') else 2,centroid_mz=np.asarray(s['vobs'],float).T if volume_mode in ('robust','precision') else None,
            spacing_tolerance_mz=spacing_tolerance_mz,spacing_tolerance_ppm=spacing_tolerance_ppm)
        v051=volume_integrator(f,rt,va,vt,**integration_options)
        from .identified_isotope_area import profiles
        # Preserve the separately approved Area calculation and its original bounds.
        area_quant=integrator(f,rt,va,vt,**integration_options) if glyconuc_active.get() else v051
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
    return results
