from __future__ import annotations
import csv, math
from dataclasses import dataclass, asdict
from pathlib import Path
import numpy as np
from scipy.signal import find_peaks, savgol_filter, peak_widths
from .mzml import iter_ms1
from .extraction import extract_window, validate_mode

PROTON=1.007276466621
C13=1.00335483507

@dataclass
class Candidate:
    code:str; library_name:str; description:str; rt:float; charge:int
    theoretical_mz:float; observed_mz:float; ppm:float; height:float; area:float
    support_scans:int; mass_score:float; isotope_spacing_score:float
    isotope_pattern_score:float; isotope_cosine:float; chrom_score:float; signal_score:float
    score:float; confidence:str
    peak_start_rt:float; peak_end_rt:float; peak_width_min:float; prominence:float; peak_purity:float
    isotope_corr_m1:float; isotope_corr_m2:float; isotope_corr_m3:float
    isotope_ratio_quality:float; isotope_apex_quality:float; centroid_spacing_quality:float
    pre_isotope_ratio:float; pre_isotope_corr:float; evidence_pass:bool
    competition_status:str="unique"; ambiguous_codes:str=""; acceptance_status:str="Review"
    mfe_probability:float=0.0; calibration_status:str=""
    raw_ms1_score:float=0.0; score_version:str="legacy"
    volume:float=0.0; peak_area:float=0.0; relative_abundance_pct:float=0.0
    summed_glycan_peak_area:float=0.0; composition_area_charge:int=0; composition_area_feature_count:int=0; composition_area_scope:str=""
    quant_rt_start:float=0.0; quant_rt_end:float=0.0; quant_apex_rt:float=0.0; quant_height:float=0.0
    quant_ion_count:int=0; quant_ions:str=""; summed_glycan_volume:float=0.0; summed_glycan_relative_pct:float=0.0
    extraction_mode:str="centroid_sum"; extraction_ppm:float=10.0
    allowed_charges:str="1;2;3"; max_charge:int=3
    glycan_quant_group:str=""; glycan_quant_owner:str=""; glycan_quant_role:str=""; glycan_quant_member_count:int=1
    near_mass_group:str=""; near_mass_parent:str=""; near_mass_excluded:bool=False
    near_mass_independent_evidence:str=""; near_mass_reason:str=""
    m_minus1_intensity:float=float('nan'); m_intensity:float=float('nan'); m_minus1_ratio:float=float('nan')
    m_minus1_nominal_intensity:float=float('nan'); near_mass_parent_ratio:float=float('nan')
    near_mass_ratio_min:float=float('nan'); near_mass_ratio_max:float=float('nan')
    near_mass_shared_scans:int=0; near_mass_shape_correlation:float=float('nan'); near_mass_spacing_error:float=float('nan')
    near_mass_exclude_ions:str="[]"
    near_mass_full_cluster_scans:int=0; near_mass_shift:int=0; near_mass_mminus1_ge2:bool=False
    near_mass_source_trace:str="[]"
    near_mass_fuc_rule:str=""
    quant_ownership_guard_iterations:int=0; quant_ownership_withheld_samples:int=0
    quant_ownership_review_required:bool=False; quant_ownership_status:str=""
    # Explainable MS1 scoring: all scores are point contributions, not gates.
    score_mass_offset_ppm:float=0.0
    score_physics_raw:float=0.0; score_physics_model:float=0.0
    score_physics_isotope:float=0.0; score_physics_purity:float=0.0
    score_physics_scans:float=0.0; score_physics_ratio:float=0.0
    score_physics_evidence:float=0.0; score_physics_total:float=0.0
    score_model_base:float=0.0; score_model_probability:float=0.0
    score_model_isotope:float=0.0; score_model_purity:float=0.0
    score_model_isotope_penalty:float=0.0; score_model_total:float=0.0
    score_winning_channel:str=""; score_competition_note:str=""
    glycan_composition:str=""; glycan_subtype:str=""; glycan_formula:str=""; neutral_mass:float=0.
    snr:float=0.
    strict_ms1_evidence_pass:bool=False
    ms1_admission_pass:bool=False; ms1_admission_reason:str=""
    ms1_joint_scan_count:int=0; ms1_joint_scan_streak:int=0
    isotope_valid_scan_count:int=0; isotope_scoring_scan_count:int=0
    isotope_signal_coverage:float=0.

def load_library(path):
    """Load an Agilent-style or simple CSV glycan library.

    Accepted headers are flexible. Required concepts are neutral mass and a glycan
    name/code. Legacy headerless/Agilent positional files remain supported.
    """
    import csv
    rows=[]
    with open(path, encoding='utf-8-sig', errors='replace', newline='') as f:
        data=list(csv.reader(f))
    if not data:return rows
    def norm(x): return ''.join(ch for ch in str(x).strip().lower() if ch.isalnum())
    aliases={
      'mass':{'mass','neutralmass','monoisotopicmass','monomass','exactmass'},
      'name':{'name','compound','compoundname','glycan','glycanname','composition','code','glycancode','libraryname'},
      'desc':{'description','desc','comment','comments','annotation','glycansubtype'} }
    header=[norm(x) for x in data[0]]
    idx={k:next((i for i,h in enumerate(header) if h in v),None) for k,v in aliases.items()}
    has_header=idx['mass'] is not None and idx['name'] is not None
    if has_header:
        for p in data[1:]:
            try: mass=float(p[idx['mass']]); name=p[idx['name']].strip()
            except (ValueError,TypeError,IndexError): continue
            if not name or not np.isfinite(mass) or mass<=0: continue
            desc=''
            if idx['desc'] is not None and idx['desc']<len(p): desc=p[idx['desc']].strip()
            code=name.replace('_','')
            # Five-column libraries use the glycan code as the stable feature name.
            rows.append((code,name,desc,mass))
    else:
        for p in data:
            if len(p)<5: continue
            try: mass=float(p[2])
            except (ValueError,TypeError): continue
            name=p[3].strip(); desc=p[4].strip()
            if not name or not np.isfinite(mass) or mass<=0: continue
            rows.append((name.replace('_',''),name,desc,mass))
    return rows

def load_ms1(path, rt_min=None, rt_max=None, mz_min=None, mz_max=None):
    scans=[]
    for r,mz,it in iter_ms1(path):
        if rt_min is not None and r < rt_min: continue
        if rt_max is not None and r > rt_max: continue
        if mz_min is not None or mz_max is not None:
            lo=0 if mz_min is None else int(np.searchsorted(mz,mz_min)); hi=len(mz) if mz_max is None else int(np.searchsorted(mz,mz_max,'right')); mz=mz[lo:hi]; it=it[lo:hi]
        scans.append((r,mz,it))
    rt=np.array([s[0] for s in scans],float); return rt, scans

def _trace(scans,target,ppm=10,extraction_mode='centroid_sum'):
    validate_mode(extraction_mode)
    y=np.zeros(len(scans)); obs=np.full(len(scans),np.nan)
    for i,(_,mz,it) in enumerate(scans):
        y[i],obs[i]=extract_window(mz,it,target,ppm,extraction_mode)
    return y,obs

def _smooth(y):
    if len(y)<5:return y.copy()
    w=min(7, len(y) if len(y)%2 else len(y)-1)
    return savgol_filter(y,w,2,mode='interp') if w>=5 else y.copy()

def _corr(a,b):
    if len(a)<3 or np.std(a)==0 or np.std(b)==0:return 0.0
    return float(np.clip(np.corrcoef(a,b)[0,1],-1,1))

def _pre_candidate_isotope_charge_check(p, m, i1, i2, om, o1, o2, theory,
                                        target, spacing, tolerance_mz, tolerance_ppm):
    """Reject demonstrated wrong M0/isotope spacing or envelope, not missing ions.

    Reuse the existing first-two-isotope ratio limits and spacing tolerance.
    Two informative raw scans are needed to call a measured contradiction;
    sparse or unresolved scans remain indeterminate for later ownership checks.
    """
    considered=[]; failures=[]
    for k in range(max(0,p-2),min(len(m),p+3)):
        if m[k]<=0.25*max(m[p],1.) or min(m[k],i1[k],i2[k])<=0:continue
        if not all(np.isfinite(v[k]) for v in (om,o1,o2)):continue
        considered.append(k)
        spacing_limit=max(float(tolerance_mz),target*float(tolerance_ppm)*1e-6)
        errors=[abs((o1[k]-om[k])-spacing),abs((o2[k]-om[k])-2*spacing)]
        ratios=np.array([1.,i1[k]/m[k],i2[k]/m[k]],float)
        expected=np.asarray(theory[:3],float)
        cosine=_cosine(ratios,expected)
        r1=ratios[1]/max(expected[1],.02)
        r2=ratios[2]/max(expected[2],.02)
        wrong_spacing=any(e>spacing_limit for e in errors)
        wrong_envelope=not (.35<=r1<=2.8 and .25<=r2<=3.5 and cosine>=.90)
        if wrong_spacing or wrong_envelope:
            failures.append((k,wrong_spacing,wrong_envelope))
    # One noisy scan, or weak absent isotopes, cannot establish an incorrect charge.
    if len(considered)>=2 and len(failures)==len(considered):
        reasons=[]
        if all(x[1] for x in failures):reasons.append('isotope_spacing_charge')
        if all(x[2] for x in failures):reasons.append('isotope_envelope')
        if not reasons:reasons.append('mixed_spacing_envelope')
        return False,';'.join(reasons),len(considered)
    return True,'supported' if len(considered)>=2 else 'insufficient_raw_scans',len(considered)

# Natural isotope abundances (mass shift -> abundance).  A glycan code h_n_f_s
# is converted to the elemental formula of an underivatized reducing N-glycan:
# h*Hex + n*HexNAc + f*Fuc + s*Neu5Ac + H2O.  This exactly reproduces the
# neutral masses in N-Glycans_Hua.csv and lets MS1 reject isotope envelopes
# that merely happen to co-elute at glycan-like m/z values.
_ISO = {
    'C': ((0,0.9893),(1,0.0107)),
    'H': ((0,0.999885),(1,0.000115)),
    'N': ((0,0.99636),(1,0.00364)),
    'O': ((0,0.99757),(1,0.00038),(2,0.00205)),
    'S': ((0,0.9499),(1,0.0075),(2,0.0425),(3,0.0001)),
    # Se uses dominant 80Se as baseline. Lighter Se isotopologues have
    # negative nominal shifts and are not represented by the M..M+3 model.
    'Se': ((0,0.4961),(2,0.0873)),
}

def _composition(name):
    """Elemental composition for legacy and compact library codes.

    The 5-column CSV formula takes precedence during analysis; this fallback
    recognizes legacy `6_2_1_0` and compact `6210` glycan codes.
    """
    import re
    value = str(name).strip()
    match = re.fullmatch(r'(\d+)_(\d+)_(\d+)_(\d+)(?:_G(\d+))?(?:_X(\d+))?', value)
    if match:
        h,n,f,s,g,x = (int(v or 0) for v in match.groups())
    else:
        match = re.fullmatch(r'(\d)(\d)(\d)(\d)(?:G(\d+))?(?:X(\d+))?', value)
        if not match:
            return None
        h,n,f,s,g,x = (int(v or 0) for v in match.groups())
    return {'C':6*h+8*n+6*f+11*s+11*g+5*x,
            'H':10*h+13*n+10*f+17*s+17*g+8*x+2,
            'N':n+s+g,
            'O':5*h+5*n+4*f+8*s+9*g+4*x+1}


def _formula_composition(formula):
    """Read atomic counts from a five-column library formula, including D.

    D is a fixed stable isotope, not naturally distributed H.  Its extra mass
    is already accounted for by the library's supplied neutral mass.
    """
    import re
    formula = str(formula).strip()
    tokens = list(re.finditer(r'(Cl|Br|[A-Z][a-z]?)(\d*)', formula))
    if not tokens or ''.join(t.group(0) for t in tokens) != formula:
        raise ValueError(f'Invalid glycan formula: {formula!r}')
    counts = {}
    for token in tokens:
        atom, qty = token.groups()
        if atom not in {'C','H','N','O','D','S','P','F','Cl','Br','Se'}:
            raise ValueError(f'Unsupported element {atom!r} in {formula!r}')
        counts[atom] = counts.get(atom,0) + int(qty or '1')
    return counts


def _library_elemental_compositions(path):
    """Map stable glycan codes to the exact elemental formulas in 5-col CSVs."""
    import csv
    mapping = {}
    with open(path, encoding='utf-8-sig', errors='replace', newline='') as stream:
        reader = csv.DictReader(stream)
        if not reader.fieldnames:
            return mapping
        names = {''.join(ch for ch in key.lower() if ch.isalnum()): key for key in reader.fieldnames}
        code_key = names.get('glycancode')
        form_key = names.get('glycanformula')
        if code_key is None or form_key is None:
            return mapping
        for row in reader:
            name = str(row.get(code_key,'')).strip()
            formula = str(row.get(form_key,'')).strip()
            if name and formula:
                mapping[name.replace('_','')] = _formula_composition(formula)
    return mapping


def _theoretical_envelope(name, kmax=3, *, composition=None):
    comp = composition if composition is not None else _composition(name)
    if comp is None:
        # Preserve legacy unknown-name behavior; all supported five-column
        # libraries and four-digit codes now resolve to their real elements.
        return np.ones(kmax+1)
    dist=np.zeros(kmax+1); dist[0]=1.0
    for elem,count in comp.items():
        if elem == 'D':
            continue  # D is explicitly labeled 2H; mass baseline already includes it
        if elem not in _ISO:
            raise ValueError(f'Unsupported element for isotope model: {elem}')
        atom=_ISO[elem]
        for _ in range(count):
            nxt=np.zeros_like(dist)
            for k in range(kmax+1):
                if dist[k]==0: continue
                for shift,ab in atom:
                    if k+shift<=kmax:nxt[k+shift]+=dist[k]*ab
            dist=nxt
    return dist/max(dist[0],1e-30)

def _cosine(a,b):
    a=np.asarray(a,float);b=np.asarray(b,float)
    den=np.linalg.norm(a)*np.linalg.norm(b)
    return float(np.dot(a,b)/den) if den else 0.0

def _gg_pick_strongest(mz, intensity, target, tolerance, blacklist=None):
    """GG-style: select the most intense non-blacklisted centroid in the m/z window."""
    lo=int(np.searchsorted(mz,target-tolerance,'left'))
    hi=int(np.searchsorted(mz,target+tolerance,'right'))
    if hi<=lo:return -1
    ids=np.arange(lo,hi,dtype=int)
    if blacklist:
        ids=ids[~np.isin(ids,np.asarray(blacklist,dtype=int))]
    if len(ids)==0:return -1
    return int(ids[int(np.argmax(intensity[ids]))])

def _gg_scan_isotope_from_spectrum(mz, intensity, target_mz, charge, theory, ppm=10.0):
    """GG's per-MS1-spectrum isotope-envelope validation and Logistic score.

    No M+1 means this scan fails the envelope check and contributes zero to
    the EIC/score trace. Isotopes are searched sequentially; after M+1 is found,
    a later missing isotope ends the envelope search rather than invalidating
    the preceding isotopes.
    """
    h_mass=1.00782503223
    tol=float(target_mz)*float(ppm)*1e-6
    mono_id=_gg_pick_strongest(mz,intensity,float(target_mz),tol)
    if mono_id<0:return 0.0,False,0,0.0
    found_mz=float(mz[mono_id]);mono=float(intensity[mono_id])
    if mono<=0:return 0.0,False,0,0.0
    spacing=h_mass/abs(int(charge))
    # GG first requires the M+1 position to exist within the normal tolerance.
    if _gg_pick_strongest(mz,intensity,found_mz+spacing,tol)<0:
        return 0.0,False,0,0.0
    actual=[1.0];present=[];picked=[];isotope_intensities=[]
    # GG then searches the complete calculated envelope sequentially at 2x tolerance.
    for k in range(1,min(4,len(theory)-1)+1):
        idx=_gg_pick_strongest(mz,intensity,found_mz+k*spacing,tol*2.0,picked)
        if idx>=0 and float(intensity[idx])>0 and idx not in picked:
            picked.append(idx);present.append(k)
            value=float(intensity[idx])/mono
            actual.append(value);isotope_intensities.append(float(intensity[idx]))
        else:
            if len(present)==0:return 0.0,False,0,0.0
            break
    m1=actual[1]
    # GG's secondary M+1 ratio plausibility check.
    if m1<0.2 or m1>5.0:
        if len(actual)>2:
            if actual[2]>m1*10 or m1<float(theory[1])*0.5 or m1>float(theory[1])*2:
                return 0.0,False,len(present),0.0
        else:
            if m1<float(theory[1])*0.5 or m1>float(theory[1])*2:
                return 0.0,False,len(present),0.0
    ratios=[];weights=[]
    for k in present:
        t=max(0.0,float(theory[k]));o=max(0.0,float(actual[k]))
        ratio=min(t,o)/max(t,o) if max(t,o)>0 else 0.0
        ratios.append(1.0/(1.0+math.exp(-10.0*(ratio-0.5))))
        weights.append(math.exp(-1.25*k))
    score=float(np.average(ratios,weights=weights))
    if len(actual)==2:score*=0.8
    # GG EIC intensity: M plus detected isotopes, capped by theoretical abundance.
    eic_intensity=mono
    for k,obs_i in zip(present,isotope_intensities):
        eic_intensity+=min(obs_i,mono*max(0.0,float(theory[k])))
    return float(np.clip(score,0.0,1.0)),True,len(present),float(eic_intensity)

def _gg_peak_isotope_score(scans,rt,target_mz,charge,theory,left,right,p,cap_left,cap_right,ppm=10.0):
    """GG-style scan scores aggregated by squared Gaussian fit weights over a peak."""
    lo=max(int(left),int(cap_left));hi=min(int(right),int(cap_right))
    if hi<lo:return 0.0,0,0
    idx=np.arange(lo,hi+1);scan_scores=np.zeros(len(idx));eic=np.zeros(len(idx));valid_n=0
    for q,scan_i in enumerate(idx):
        _,mz,intensity=scans[int(scan_i)]
        score,valid,nfound,eic_intensity=_gg_scan_isotope_from_spectrum(
            mz,intensity,target_mz,charge,theory,ppm)
        if valid:
            scan_scores[q]=score;eic[q]=eic_intensity;valid_n+=1
    if valid_n==0:return 0.0,0,len(idx)
    x=np.asarray(rt[idx],float);span=max(float(x[-1]-x[0]),1e-8)
    dt=float(np.median(np.diff(rt))) if len(rt)>1 else span
    amp0=max(float(np.max(eic)),1.0);mu0=float(x[int(np.argmax(eic))]);sig0=max(span/4.0,dt)
    def _gaussian(xx,amp,mu,sigma):
        return amp*np.exp(-0.5*((xx-mu)/sigma)**2)
    try:
        from scipy.optimize import curve_fit
        pars,_=curve_fit(_gaussian,x,eic,p0=[amp0,mu0,sig0],
            bounds=([0.0,float(x[0]),max(dt*0.25,1e-6)],
                    [amp0*5+1.0,float(x[-1]),max(span*3,dt*2)]),maxfev=2000)
        weights=np.square(_gaussian(x,*pars))
    except Exception:
        weights=np.square(_gaussian(x,amp0,mu0,sig0))
    if not np.any(weights>0):weights=np.ones_like(scan_scores)
    return float(np.clip(np.average(scan_scores,weights=weights),0.0,1.0)),valid_n,len(idx)

def _deblend_peaks(sm, peaks, rt, valley_fraction=0.82):
    """Stable v0.83 candidate policy: retain distinct detected apices.

    Experimental peak-group merging must be done after candidate generation,
    with an independently validated feature and ion-ownership model. Do not
    modify the candidate population during this stable-volume pipeline.
    """
    return np.unique(np.asarray(peaks, dtype=int))

def _same_scan_feature(a,b,rt):
    if a.code != b.code:
        return False
    if int(np.argmin(abs(rt-a.rt))) != int(np.argmin(abs(rt-b.rt))):
        return False
    inter=max(0.,min(a.peak_end_rt,b.peak_end_rt)-max(a.peak_start_rt,b.peak_start_rt))
    shorter=max(1e-9,min(a.peak_end_rt-a.peak_start_rt,b.peak_end_rt-b.peak_start_rt))
    return inter/shorter >= .8

def _consolidate_same_scan(pool,rt):
    kept=[]
    for a in sorted(pool,key=lambda x:(x.score,x.mfe_probability,x.height),reverse=True):
        if not any(_same_scan_feature(a,b,rt) for b in kept):
            kept.append(a)
    return kept

def _peak_bounds(sm, peaks, p, rt):
    """Bound a feature by adjacent valleys and a 5% apex floor."""
    p=int(p); peaks=np.asarray(peaks,dtype=int); pos=int(np.where(peaks==p)[0][0])
    left_limit=0 if pos==0 else int(peaks[pos-1])
    right_limit=len(sm)-1 if pos==len(peaks)-1 else int(peaks[pos+1])
    left=p
    floor=max(0.0,float(sm[p])*.05)
    while left>left_limit and sm[left]>floor: left-=1
    if pos>0:
        valley=left_limit+int(np.argmin(sm[left_limit:p+1])); left=max(left,valley)
    right=p
    while right<right_limit and sm[right]>floor: right+=1
    if pos<len(peaks)-1:
        valley=p+int(np.argmin(sm[p:right_limit+1])); right=min(right,valley)
    if right<=left: left=max(0,p-2); right=min(len(sm)-1,p+2)
    return left,right

def _quantify_selected_features(mzml_path, candidates, ppm, extraction_mode='centroid_sum', charges=(1,2,3), quant_policy="guarded_v059", **limits):
    """Attach quantitative fields to the final retained RT-resolved features.

    Distinct chromatographic lobes remain independent. Glycan charge members
    retain their scored candidate rows and competition evidence, but their trace
    collectors skip duplicate integration. RNA assigns its own MS2 ownership.
    Quantitation is mandatory on every finalization path.
    """
    if not candidates:
        return []
    from .quantitation import quantify_features
    candidates=sorted(candidates, key=lambda x:x.rt)
    q=quantify_features(mzml_path, [asdict(x) for x in candidates], ppm=ppm, extraction_mode=extraction_mode, charges=charges, quant_policy=quant_policy, **limits)
    for a,d in zip(candidates,q):
        # Retain exact native ion bounds privately for source-level ownership.
        # This is not an exported parameter or a change to the integrator.
        a._quant_ion_details=d.get('quant_ion_details','[]')
        a.allowed_charges=';'.join(map(str,charges)); a.max_charge=max(charges)
        a.extraction_mode=extraction_mode; a.extraction_ppm=float(ppm)
        for k,v in d.items(): setattr(a,k,v)
        a.area=a.peak_area
    return candidates

def _quantify_isolated_reviews(mzml_path, strong, all_candidates, rt, ppm, extraction_mode, charges, quant_policy="guarded_v059", **limits):
    """Experimental, reference-blind tiering. Low-confidence ions must not alter
    charge competition or volume assignment for already retained strong features.
    Review tier is quantified separately; this is NOT an accepted identification.
    """
    strong_quant = _quantify_selected_features(mzml_path, strong, ppm, extraction_mode, charges, quant_policy, **limits)
    pool = [a for a in all_candidates if 45. <= a.score < 65.
            and a.isotope_cosine >= .95 and a.support_scans >= 4]
    weak = [a for a in _consolidate_same_scan(pool, rt)
            if not any(_same_scan_feature(a, b, rt) for b in strong)]
    if not weak:
        return strong_quant
    for a in weak:
        a.acceptance_status = "Review"
        a.confidence = "Low"
        a.calibration_status = "v0.63 isolated 45-65 isotope review, not accepted"
    weak_quant = _quantify_selected_features(mzml_path, weak, ppm, extraction_mode, charges, quant_policy, **limits)
    both = sorted(strong_quant + weak_quant, key=lambda f: f.rt)
    from .composition_area import assign_composition_areas
    # Update only composition totals over the combined results, not per-feature area.
    _d=[dict(peak_area=a.peak_area) for a in both]
    assign_composition_areas([asdict(a) for a in both],_d)
    for a,v in zip(both,_d):
        a.summed_glycan_peak_area=v['summed_glycan_peak_area']
        a.composition_area_charge=v['composition_area_charge']
        a.composition_area_feature_count=v['composition_area_feature_count']
        a.composition_area_scope=v['composition_area_scope']
    total = sum(max(0., a.volume) for a in both) or 1.
    sums = {}
    for a in both: sums[a.code] = sums.get(a.code, 0.) + max(0., a.volume)
    for a in both:
        a.relative_abundance_pct = 100 * max(0., a.volume) / total
        a.summed_glycan_volume = sums[a.code]
        a.summed_glycan_relative_pct = 100 * sums[a.code] / total
    from .isomer_abundance import assign_isomer_relative_abundance
    assign_isomer_relative_abundance([asdict(a) for a in both], [a.__dict__ for a in both])
    return both

def _fuc_neuac_check_order(candidates):
    """Check coeluting 2-Fuc alternatives before their 1-Neu5Ac partners."""
    import re
    compositions={}
    by_composition={}
    for index,candidate in enumerate(candidates):
        text=str(getattr(candidate,'glycan_composition',''))
        parts=re.findall(r'([HNFAGX])(\d+)',text)
        if not parts or ''.join(key+value for key,value in parts)!=text:
            continue
        counts=dict((key,int(value)) for key,value in parts)
        key=tuple(counts.get(letter,0) for letter in 'HNFAGX')
        compositions[index]=key
        by_composition.setdefault(key,[]).append(index)
    paired=set()
    for index,(h,n,f,a,g,x) in compositions.items():
        if a<1:
            continue
        lower=candidates[index]
        for other in by_composition.get((h,n,f+2,a-1,g,x),[]):
            higher=candidates[other]
            overlap=min(lower.peak_end_rt,higher.peak_end_rt)>=max(lower.peak_start_rt,higher.peak_start_rt)
            if overlap or abs(lower.rt-higher.rt)<=.7:
                paired.update((index,other))
    first=sorted(paired,key=lambda index:(-compositions[index][2],index))
    return first+[index for index in range(len(candidates)) if index not in paired]


def _exclude_glycan_m_minus1(candidates, rt, scans, ppm):
    """Apply background-qualified M-1 rejection with a 1% peak-height guard."""
    traces = {}
    retained = set()
    for index in _fuc_neuac_check_order(candidates):
        candidate = candidates[index]
        # These paired candidates were already assessed against actual parent
        # sources. A nominal/background M-1 alone must not veto that decision.
        if getattr(candidate,'near_mass_fuc_rule','').startswith('assessed:'):
            retained.add(index)
            continue
        target = candidate.theoretical_mz - C13 / candidate.charge
        for mz in (target, candidate.theoretical_mz):
            if mz not in traces:
                traces[mz] = _trace(scans, mz, ppm, 'centroid_sum')[0]
        start = candidate.peak_start_rt
        end = candidate.peak_end_rt
        if (np.isfinite(candidate.quant_rt_start) and np.isfinite(candidate.quant_rt_end)
                and candidate.quant_rt_end > candidate.quant_rt_start):
            start = min(start, candidate.quant_rt_start)
            end = max(end, candidate.quant_rt_end)
        left = int(np.searchsorted(rt, start - 1e-9, 'left'))
        right = int(np.searchsorted(rt, end + 1e-9, 'right'))
        minus = traces[target][left:right]
        mono = traces[candidate.theoretical_mz][left:right]
        if len(mono) == 0 or np.max(minus, initial=0.) <= 0.01 * np.max(mono, initial=0.):
            retained.add(index)
            continue
        flank_width = max(end - start, 0.15)
        outer_left = int(np.searchsorted(rt, start - flank_width, 'left'))
        outer_right = int(np.searchsorted(rt, end + flank_width, 'right'))
        flanks = np.concatenate((traces[target][outer_left:left], traces[target][right:outer_right]))
        baseline = float(np.median(flanks)) if len(flanks) else 0.
        noise = max(1., 1.4826 * float(np.median(np.abs(flanks - baseline)))) if len(flanks) else 1.
        above = minus > baseline + 3. * noise
        sustained = len(above) >= 3 and bool(np.any(above[:-2] & above[1:-1] & above[2:]))
        if not sustained:
            retained.add(index)
    return [candidate for index, candidate in enumerate(candidates) if index in retained]


def analyze(mzml_path, library_path, ppm=10.0, charges=(1,2,3), min_height=0,
            score_threshold=65, same_rt_tol=0.18, return_all_candidates=False, extraction_mode='centroid_sum', rt_min=None, rt_max=None, mz_min=None, mz_max=None,
            relative_height_pct=0.0, spacing_tolerance_mz=0.0015, spacing_tolerance_ppm=15.0, ms1_mass_error_ppm=None, quant_policy="guarded_v059", candidate_policy="classifier", acceptance_policy="strict_ms1_rescue", isotope_shoulder_rescue=False, max_isotope=8, peak_detection_policy="glycandia", near_mass_method=None, apply_monoisotopic_guard=True):
    glycan_m_minus1_guard=(near_mass_method or {}).get('extraction_mode_type','Glycan')=='Glycan'
    if glycan_m_minus1_guard:
        apply_monoisotopic_guard=True
    validate_mode(extraction_mode)
    if peak_detection_policy not in ('legacy', 'dia_lobes_v1', 'glycandia'):
        raise ValueError('Unknown peak detection policy: ' + str(peak_detection_policy))
    charges=tuple(sorted(set(charges)))
    if not charges or any(z not in (1,2,3) for z in charges):
        raise ValueError('Allowed charges must be a nonempty subset of (1,2,3)')
    rt,scans=load_ms1(mzml_path,rt_min,rt_max,mz_min,mz_max); lib=load_library(library_path); out=[]
    from .library_metadata import read_glycan_metadata
    library_metadata=read_glycan_metadata(library_path)
    formula_compositions=_library_elemental_compositions(library_path)
    pre_candidate_decisions=[]
    if len(rt)==0:return []
    ppm=float(ppm if ms1_mass_error_ppm is None else ms1_mass_error_ppm)
    dt=float(np.median(np.diff(rt))) if len(rt)>1 else .08
    for code,name,desc,mass in lib:
      theory=_theoretical_envelope(name,3,composition=formula_compositions.get(code))
      theory_gg=_theoretical_envelope(name,4,composition=formula_compositions.get(code))
      for z in charges:
        target=(mass+z*PROTON)/z; sp=C13/z
        M,obs=_trace(scans,target,ppm,extraction_mode); sm=_smooth(M)
        effective_min=max(float(min_height),float(np.max(sm))*max(0.0,float(relative_height_pct))/100.0)
        if np.max(sm)<effective_min: continue
        prom=max(effective_min*.5,np.max(sm)*.05)
        peaks,_=find_peaks(sm,height=effective_min,prominence=prom,distance=1)
        # v0.73: do not skip isotope-supported shoulders merely because
        # the monoisotopic trace has no standalone local maximum.
        if not len(peaks) and not isotope_shoulder_rescue and peak_detection_policy == 'legacy': continue
        boundary_signal=sm
        if peak_detection_policy in ('dia_lobes_v1', 'glycandia'):
            from .dia_peak_detection import detect_dia_lobes
            if peak_detection_policy == 'glycandia':
                from .dia_peak_detection import detect_gd_peaks
                peaks,boundary_signal=detect_gd_peaks(M,rt,min_height,relative_height_pct)
            else:
                peaks,boundary_signal=detect_dia_lobes(M,min_height,relative_height_pct)
            native_detected_peaks=peaks.copy()
            if peak_detection_policy == 'glycandia' and not return_all_candidates:
                from .isotope_peak_recovery import recover
                ri1,ro1=_trace(scans,target+sp,ppm,extraction_mode)
                ri2,ro2=_trace(scans,target+2*sp,ppm,extraction_mode)
                peaks=recover(M,ri1,ri2,obs,ro1,ro2,rt,peaks,theory,target,z,ppm,
                              spacing_tolerance_mz,spacing_tolerance_ppm,min_height,relative_height_pct)
            if not len(peaks): continue
        else:
            native_detected_peaks=peaks.copy()
        peaks=_deblend_peaks(sm,peaks,rt)
        original_peaks=peaks.copy()
        original_apices=set(int(q) for q in original_peaks)
        I1,obs1=_trace(scans,target+sp,ppm,extraction_mode); I2,obs2=_trace(scans,target+2*sp,ppm,extraction_mode); I3,obs3=_trace(scans,target+3*sp,ppm,extraction_mode)
        if apply_monoisotopic_guard:
            Im1,obsm1=_trace(scans,target-sp,ppm,extraction_mode)
            sm1=_smooth(Im1)
        else:
            Im1=np.zeros_like(M);obsm1=np.full_like(M,np.nan);sm1=np.zeros_like(M)
        s1,s2,s3=map(_smooth,(I1,I2,I3))
        # v0.29 molecular-feature rescue: detect coherent isotope-cluster maxima,
        # including shoulders that are not local maxima in the monoisotopic XIC.
        # Each isotope channel is robustly normalized before a geometric evidence
        # trace is formed, so no single abundant isotope/charge can dictate RT.
        chans=(sm,s1,s2)
        norms=[]
        for sx in chans:
            pos=sx[sx>0]
            scale=float(np.percentile(pos,99.5)) if len(pos) else 1.0
            norms.append(np.maximum(sx,0)/max(scale,1.0))
        mfe=np.exp(np.mean(np.log(np.asarray(norms)+0.02),axis=0))-0.02
        mfe_peaks,_=find_peaks(mfe,height=0.01,prominence=0.002,
                               distance=1)
        # A molecular feature still needs a measurable monoisotopic signal.
        baseline_mfe_peaks=np.asarray([q for q in mfe_peaks if sm[q]>=effective_min],dtype=int)
        baseline_all_peaks=np.unique(np.r_[original_peaks,baseline_mfe_peaks]).astype(int)
        baseline_all_apices=set(int(q) for q in baseline_all_peaks)
        if isotope_shoulder_rescue:
            # Only rescue measurable monoisotopic shoulders with concurrent
            # M+1 and M+2 signals; do not treat isotope-only spikes as peaks.
            shoulder_floor = 0.6 * effective_min
            new_shoulder_peaks=np.asarray([q for q in mfe_peaks
                if sm[q]>=shoulder_floor
                and s1[q]>max(30., 0.04*sm[q])
                and s2[q]>max(20., 0.02*sm[q])],dtype=int)
            mfe_peaks=np.unique(np.r_[baseline_mfe_peaks,new_shoulder_peaks]).astype(int)
        else:
            mfe_peaks=np.asarray([q for q in mfe_peaks if sm[q]>=effective_min],dtype=int)
        peaks=np.unique(np.r_[peaks,mfe_peaks]).astype(int)
        if peak_detection_policy in ('dia_lobes_v1', 'glycandia'):
            # Isotopes score each canonical lobe, never add a shifted apex.
            peaks=original_peaks
            baseline_all_peaks=peaks
            baseline_all_apices=set(map(int,peaks))
        if not len(peaks):continue
        for p in peaks:
            # Original candidate boundaries must remain identical when shoulder
            # discovery is enabled; new shoulders use their own peak partition.
            bound_peaks=(baseline_all_peaks if int(p) in baseline_all_apices else peaks)
            # Supplementary detections must not move existing candidate boundaries.
            if peak_detection_policy == 'glycandia' and not return_all_candidates and int(p) in set(map(int,native_detected_peaks)):
                bound_peaks=native_detected_peaks
            left,right=_peak_bounds(boundary_signal,bound_peaks,p,rt)
            if (near_mass_method or {}).get('extraction_mode_type')=='Glyco-nucleoside':
                from .glyconuc_m1_admission import has_m1
                if not has_m1(M,I1,obs,obs1,target,sp,ppm,left,right,
                              spacing_tolerance_mz,spacing_tolerance_ppm):
                    continue
            # isotope scoring uses the chromatographic feature itself, capped to
            # +/-0.55 min so unrelated baseline regions do not inflate correlation.
            cap=max(3,int(.55/max(dt,1e-6))); a=max(left,p-cap); b=min(right+1,p+cap+1); sl=slice(a,b)
            # require coherent isotope evidence, not a single apex stick
            c1=max(0,_corr(sm[sl],s1[sl])); c2=max(0,_corr(sm[sl],s2[sl])); c3=max(0,_corr(sm[sl],s3[sl]))
            coelute=0.55*c1+0.30*c2+0.15*c3
            # Compare the observed apex M..M+3 envelope with the theoretical
            # elemental isotope envelope, rather than rewarding co-elution alone.
            obs_env=np.array([max(0,float(x[p])) for x in (sm,s1,s2,s3)],float)
            obs_rel=obs_env/max(obs_env[0],1.0)
            pattern_cos=_cosine(obs_rel,theory)
            # Log-ratio agreement is sensitive to grossly wrong M+1/M+2 ratios.
            # Compare isotope ratios directly.  log1p alone was too forgiving for
            # weak unrelated ions; use log-ratios with a small floor instead.
            ratio_logerr=float(np.mean(np.abs(np.log((obs_rel[1:]+0.02)/(theory[1:]+0.02)))))
            ratio_quality=float(np.exp(-1.35*ratio_logerr))
            # Isotope chromatograms must apex together with M (within ~2 scans).
            apex_offsets=[]
            for sx in (s1,s2,s3):
                if np.max(sx[sl])>max(100,float(sm[p])*.01):
                    apex_offsets.append(abs((a+int(np.argmax(sx[sl])))-p))
            apex_quality=float(np.exp(-0.7*np.mean(apex_offsets))) if apex_offsets else 0.0
            # Verify observed centroid spacing, not just the requested extraction window.
            spacing_q=[]
            for k,oo in ((1,obs1),(2,obs2),(3,obs3)):
                if np.isfinite(obs[p]) and np.isfinite(oo[p]) and M[p]>0:
                    e=abs((oo[p]-obs[p])-k*sp)
                    spacing_q.append(math.exp(-e/max(float(spacing_tolerance_mz),target*float(spacing_tolerance_ppm)*1e-6,1e-9)))
            centroid_spacing=float(np.mean(spacing_q)) if spacing_q else 0.0
            iso_cos=pattern_cos
            iso_spacing=20*(0.45*coelute+0.35*apex_quality+0.20*centroid_spacing)
            # TEST v2: match GG's isotope scoring at every MS1 scan.
            # Scans without M+1 are invalid/zero-contribution; valid scans are
            # combined with squared Gaussian-fit weights over the chromatographic peak.
            if glycan_m_minus1_guard:
                from .glycan_ms1_evidence import peak_score
                iso_pattern,gg_valid_scans,gg_window_scans,iso_coverage=peak_score(
                    scans,target,z,theory_gg,a,b-1,ppm,
                    spacing_tolerance_mz,spacing_tolerance_ppm)
            else:
                iso_pattern,gg_valid_scans,gg_window_scans=_gg_peak_isotope_score(
                    scans,rt,target,z,theory_gg,left,right,p,a,b-1,ppm)
            iso_pattern*=25.0
            # Reject envelopes whose first two isotope ratios are grossly incompatible
            # with the elemental composition. This is an MS1-only false-positive guard.
            r1=obs_rel[1]/max(theory[1],0.02); r2=obs_rel[2]/max(theory[2],0.02)
            envelope_gate=(0.35<=r1<=2.8 and 0.25<=r2<=3.5 and pattern_cos>=0.90)
            if not envelope_gate:
                # Preserve the existing spacing-component penalty. Remove only
                # the former 0.35 multiplier from the isotope-distribution score.
                iso_spacing*=0.55
            # The lower-mass monoisotopic guard is Glycan-only when enabled.
            # RNA and Glyco-nucleoside pass apply_monoisotopic_guard=False.
            if apply_monoisotopic_guard:
                pre_ratio=float(np.max(sm1[sl]))/max(float(sm[p]),1)
                pre_corr=max(0,_corr(sm[sl],sm1[sl]))
                if pre_ratio>0.25 and pre_corr>0.75:
                    penalty=max(0.15,1.0-min(0.85,pre_ratio))
                    iso_spacing*=penalty
            else:
                pre_ratio=0.0;pre_corr=0.0
            valid=obs[sl][np.isfinite(obs[sl])]
            if len(valid):
                # intensity weighted observed m/z near apex when possible
                q=max(a,p-1); r=min(b,p+2); vv=obs[q:r]; ww=M[q:r]; ok=np.isfinite(vv)&(ww>0)
                om=float(np.average(vv[ok],weights=ww[ok])) if ok.any() else float(np.median(valid))
            else: om=target
            err=(om-target)/target*1e6; ae=abs(err)
            mass_score=25*(1 if ae<=2 else .88 if ae<=3 else .72 if ae<=5 else .4 if ae<=8 else .2 if ae<=10 else 0)
            # chromatographic quality: support, prominence, peak separation and width.
            local=sm[sl]; baseline=float(np.percentile(local,20)); noise=float(np.median(np.abs(local-np.median(local)))*1.4826)+1
            snr=max(0,(float(sm[p])-baseline)/noise); support=int(np.sum(M[sl]>max(100,float(sm[p])*.02)))
            left_base=float(np.min(sm[left:p+1])) if p>left else baseline
            right_base=float(np.min(sm[p:right+1])) if right>p else baseline
            prom_obs=max(0.0,float(sm[p])-max(left_base,right_base))
            purity=float(np.clip(prom_obs/max(float(sm[p]),1.0),0,1))
            width_min=max(dt,float(rt[right]-rt[left]))
            width_q=float(np.exp(-max(0,width_min-1.6)/1.2)) * min(1.0,width_min/0.06)
            chrom=20*min(1,support/5)*min(1,purity/.55)*(0.75+0.25*width_q)
            signal=10*min(1, math.log10(1+snr)/2)
            score=mass_score+iso_spacing+iso_pattern+chrom+signal
            # v0.14 strict MS1 evidence gate. High confidence is not reachable by
            # accumulating unrelated partial scores: M+1 and M+2 must both track M,
            # the isotope ratios/centroid spacing must be credible, and the feature
            # needs enough consecutive scans and chromatographic separation.
            evidence_pass=bool(
                envelope_gate and c1>=0.84 and c2>=0.78 and
                ratio_quality>=0.60 and apex_quality>=0.45 and
                centroid_spacing>=0.65 and (support>=6 or (support>=5 and c1>=.95 and c2>=.95 and pattern_cos>=.99 and centroid_spacing>=.90 and purity>=.70 and pre_ratio<.10)) and purity>=0.35 and
                (not apply_monoisotopic_guard or not (pre_ratio>0.30 and pre_corr>0.80))
            )
            # Evidence is a scored feature, never a hard acceptance cap.
            conf='High' if score>=80 and evidence_pass else 'Medium' if score>=65 else 'Low'
            strict_ms1_evidence = evidence_pass
            if glycan_m_minus1_guard:
                from .glycan_ms1_evidence import admission
                glycan_admission = admission(M,I1,obs,obs1,target,sp,ppm,a,b-1,p,
                                             spacing_tolerance_mz,spacing_tolerance_ppm)
                evidence_pass = bool(glycan_admission[0])
                if return_all_candidates and not evidence_pass:
                    continue
            # Keep the full MS1 molecular-feature candidate pool until the calibrated
            # evidence model has evaluated it. Filtering here made ambiguity depend
            # on the user score threshold and deleted valid isotope-rich shoulders.
            if not return_all_candidates:
                if (near_mass_method or {}).get('extraction_mode_type')=='RNA':
                    # RNA identity is established after detection by measured
                    # precursor, optional isotope spacing/coelution and MS2.
                    # No M+1/M ratio or M+2-presence admission requirement.
                    from .rna_optional_isotopes import precursor_admission
                    admissible,reason,informative=precursor_admission(
                        M,obs,target,ppm,int(left),int(right))
                else:
                    admissible,reason,informative=_pre_candidate_isotope_charge_check(
                        int(p),M,I1,I2,obs,obs1,obs2,theory,target,sp,
                        spacing_tolerance_mz,spacing_tolerance_ppm)
                if glycan_m_minus1_guard:
                    if not glycan_admission[0] or not admissible:
                        from .glycan_ms1_evidence import coherent_peak_support
                        def has_alternative_charge(indices, mono):
                            if 2 * z not in charges:
                                return False
                            evidence = np.zeros(len(indices), dtype=int)
                            for offset in (.5, 1.5):
                                for j, index in enumerate(indices):
                                    _, mz, intensity = scans[index]
                                    value, _ = extract_window(
                                        mz, intensity, target + offset * sp, ppm, extraction_mode)
                                    evidence[j] += value > .10 * mono[j]
                            return np.count_nonzero(evidence == 2) >= 2
                        informative=glycan_admission[2]
                        coherent = coherent_peak_support(
                            rt,M,I1,I2,Im1,obs,obs1,obs2,theory,target,sp,a,b-1,dt,
                            spacing_tolerance_mz,spacing_tolerance_ppm,has_alternative_charge)
                        if coherent:
                            reason,informative=coherent
                            glycan_admission=(True,reason,informative,glycan_admission[3])
                            admissible=evidence_pass=True
                        elif not glycan_admission[0]:
                            admissible,reason=False,glycan_admission[1]
                            informative=glycan_admission[2]
                    else:
                        reason=glycan_admission[1]
                        informative=glycan_admission[2]
                if apply_monoisotopic_guard:
                    raw_apex=left+int(np.argmax(M[left:right+1]))
                    if M[raw_apex]<=0:
                        admissible,reason=False,'missing_raw_M0_at_apex'
                    pre_candidate_decisions.append(dict(code=code,charge=z,rt=float(rt[p]),
                        theoretical_mz=target,observed_mz=float(om),
                        raw_apex_rt=float(rt[raw_apex]),raw_M_intensity=float(M[raw_apex]),
                        raw_M_minus_1_intensity=float(Im1[raw_apex]),
                        raw_M_minus_1_mz=float(obsm1[raw_apex]),
                        informative_scans=informative,decision='accept' if admissible else 'reject',
                        reason=reason,raw_score=float(score),snr=float(snr)))
                    if not admissible:continue
            if score < 0: continue
            area=float(np.trapezoid(np.maximum(sm[sl],0),rt[sl]))
            candidate=Candidate(code,name,desc,float(rt[p]),z,target,om,err,float(sm[p]),area,support,mass_score,iso_spacing,iso_pattern,iso_cos,chrom,signal,score,conf,float(rt[left]),float(rt[right]),width_min,prom_obs,purity,c1,c2,c3,ratio_quality,apex_quality,centroid_spacing,pre_ratio,pre_corr,evidence_pass)
            meta=library_metadata.get(code,{})
            candidate.glycan_composition=meta.get('Glycan Composition','')
            candidate.glycan_subtype=meta.get('Glycan Subtype','')
            candidate.glycan_formula=meta.get('Glycan Formula','')
            candidate.neutral_mass=mass
            candidate.snr=float(snr)
            if glycan_m_minus1_guard:
                candidate.strict_ms1_evidence_pass=bool(strict_ms1_evidence)
                candidate.ms1_admission_pass=bool(glycan_admission[0])
                candidate.ms1_admission_reason=glycan_admission[1]
                candidate.ms1_joint_scan_count=glycan_admission[2]
                candidate.ms1_joint_scan_streak=glycan_admission[3]
                candidate.isotope_valid_scan_count=gg_valid_scans
                candidate.isotope_scoring_scan_count=gg_window_scans
                candidate.isotope_signal_coverage=iso_coverage
            out.append(candidate)
    if return_all_candidates:
        if glycan_m_minus1_guard:
            guard_rt,guard_scans=(rt,scans) if mz_min is None and mz_max is None else load_ms1(mzml_path,rt_min,rt_max)
            out=_exclude_glycan_m_minus1(out,guard_rt,guard_scans,ppm)
        for a in out:
            a.allowed_charges=';'.join(map(str,charges)); a.max_charge=max(charges)
            a.extraction_mode=extraction_mode; a.extraction_ppm=float(ppm)
        return out
    # Keep the pre-candidate evidence trail outside the formal result schema.
    from .near_mass_filter import _AUDIT_PATH
    if _AUDIT_PATH is not None:
        path=Path(_AUDIT_PATH).with_name('pre_candidate_decisions.csv')
        with path.open('w',newline='',encoding='utf-8') as handle:
            writer=csv.DictWriter(handle,fieldnames=['code','charge','rt','theoretical_mz',
                'observed_mz','raw_apex_rt','raw_M_intensity','raw_M_minus_1_intensity',
                'raw_M_minus_1_mz','informative_scans','decision','reason','raw_score','snr'])
            writer.writeheader();writer.writerows(pre_candidate_decisions)
    # v0.97: Score ALL physically detected candidates before applying a user cutoff.
    # MFE, isotope and competition signals are evidence, NOT automatic exclusion gates.
    # The GUI passes score_threshold=0 for an unfiltered score table and applies
    # its user chosen threshold at display/export time.
    if not out:
        return []
    # Near-mass hypotheses require the provisional pool for comparison, but
    # confirmed aliases leave it before the final candidate/scoring population.
    method=dict(near_mass_method or {})
    if not method.get('skip_near_mass_filter',False):
        from .near_mass_filter import assess,profile_source,write_audit
        from .scan_store import cached
        store=cached(mzml_path)
        if store is not None and len(store.get('ms1_ids',[]))==len(store['ms1']):
            method['_scan_ids']=[sid for sid,(scan_rt,_,_) in zip(store['ms1_ids'],store['ms1'])
                                 if (rt_min is None or scan_rt>=rt_min) and (rt_max is None or scan_rt<=rt_max)]
        records=[asdict(a) for a in out]
        competition_method=dict(method or {})
        if not apply_monoisotopic_guard:
            competition_method['m_minus1_enabled']=False
        profile=profile_source(mzml_path)
        evidence=assess(records,rt,scans,'Glycan',ppm,competition_method,profile)
        if glycan_m_minus1_guard:
            from .glycan_ms1_evidence import conflicting_bridged_features
            conflicts=conflicting_bridged_features(out,evidence)
            if conflicts:
                out=[candidate for i,candidate in enumerate(out) if i not in conflicts]
                records=[record for i,record in enumerate(records) if i not in conflicts]
                evidence=assess(records,rt,scans,'Glycan',ppm,competition_method,profile)
        write_audit(records,evidence,'Glycan')
        for a,extra in zip(out,evidence):
            for key,value in extra.items():setattr(a,key,value)
        out=[a for a in out if not a.near_mass_excluded]
    if not out:return []
    try:
        import joblib
        bundle_path=Path(__file__).resolve().parents[1] / 'models' / 'mfe_calibrator_v031.joblib'
        bundle=joblib.load(bundle_path) if bundle_path.exists() else None
        if bundle is not None:
            feats=bundle['features']; rank_cols=bundle['rank_cols']
            raw=[]
            for a in out:
                d={k:float(getattr(a,k,0.0) or 0.0) for k in set(feats)|set(rank_cols)}
                d['ppm']=abs(d.get('ppm',0.0))
                d['height']=math.log1p(max(0.0,d.get('height',0.0)))
                d['prominence']=math.log1p(max(0.0,d.get('prominence',0.0)))
                raw.append(d)
            from scipy.stats import rankdata
            for col in rank_cols:
                ranks=rankdata(np.asarray([r[col] for r in raw],float),method='average')/max(1,len(raw))
                for i,r in enumerate(raw): r[col+'_rank']=float(ranks[i])
            from .model_execution import predict_proba
            prob=predict_proba(bundle['model'],np.asarray([[r.get(k,0.0) for k in feats] for r in raw],float))[:,1]
            for a,pv in zip(out,prob): a.mfe_probability=float(pv)
    except Exception as exc:
        # Scoring must not silently discard candidates if an optional model fails.
        for a in out:
            a.calibration_status='MFE model unavailable: '+str(type(exc).__name__)

    # Only accepted candidates now reach scoring and quantitation.
    scored=apply_unified_scores(out, cutoff=float(score_threshold))
    # RNA requests return_all_candidates above and assigns its own MS2 ownership.
    # Glycan keeps every scored hypothesis but integrates each coeluting charge group once.
    from .glycan_feature_identity import group_charge_features
    group_charge_features(scored,rt,lambda a:_trace(scans,a.theoretical_mz,ppm,extraction_mode)[0],ppm,
                          observed_trace_getter=lambda a,k:_trace(scans,a.theoretical_mz+k*C13/a.charge,ppm,extraction_mode)[1])
    _quantify_selected_features(mzml_path, scored, ppm, extraction_mode,
                               charges, quant_policy=quant_policy,
                               max_isotope=max_isotope, spacing_tolerance_mz=spacing_tolerance_mz,
                               spacing_tolerance_ppm=spacing_tolerance_ppm, rt_min=rt_min,rt_max=rt_max,mz_min=mz_min,mz_max=mz_max)
    from .source_feature_reconcile import reconcile
    reconcile(scored, scans, ppm)
    for a in scored:
        if a.glycan_quant_role=='charge_member':
            a.area=0.;a.volume=0.;a.peak_area=0.;a.quant_height=0.
            a.allowed_charges=';'.join(map(str,charges));a.max_charge=max(charges)
            a.extraction_mode=extraction_mode;a.extraction_ppm=float(ppm)
    if glycan_m_minus1_guard:
        guard_rt,guard_scans=(rt,scans) if mz_min is None and mz_max is None else load_ms1(mzml_path,rt_min,rt_max)
        scored=_exclude_glycan_m_minus1(scored,guard_rt,guard_scans,ppm)
    return sorted(scored,key=lambda a:a.rt)

    # Legacy hidden-classifier gates removed in v0.99.

def apply_unified_scores(cands, *, cutoff=80.0, model_cutoff=0.5):
    """Use the five existing MS1 components for the final Glycan Score.

    Legacy Physics/Model components remain diagnostic fields so the existing
    export schema and non-scoring MFE evidence stay available. Neither legacy
    channel contributes to the final Score or changes the five formulas.
    """
    cutoff=float(cutoff)
    # v0.81 experimental: estimate within-run systematic mass offset from
    # unique, isotope-coherent features. Never use sample name, MH, or RT.
    # Do NOT change candidate extraction ppm or quantification window.
    calibrants=[a.ppm for a in cands
                if a.competition_status=='unique'
                and a.isotope_cosine>=0.98 and a.support_scans>=6
                and np.isfinite(a.ppm)]
    mass_offset=0.0
    if len(calibrants)>=20:
        med=float(np.median(calibrants))
        mad=float(np.median(np.abs(np.asarray(calibrants)-med)))
        if 3.0<=abs(med)<=8.0 and mad<=1.5:
            mass_offset=med
    def _mass_component(ppm_abs):
        e=abs(float(ppm_abs))
        return 25.0 if e<=2 else 22.0 if e<=3 else 18.0 if e<=5 else 10.0 if e<=8 else 5.0 if e<=10 else 0.0
    for a in cands:
        # The prior raw score contains original mass_score. Replace that
        # component, leaving all isotope/RT/height evidence untouched.
        prior_ms1_evidence=float(np.clip(getattr(a, 'raw_ms1_score', 0),0,100))
        original_raw=float(np.clip(a.score,0,100))
        corrected_mass=_mass_component(a.ppm-mass_offset)
        raw=float(np.clip(original_raw-float(a.mass_score)+corrected_mass,0,100))
        a.mass_score=corrected_mass

        prob=float(np.clip(a.mfe_probability,0,1))
        iso=float(np.clip(a.isotope_cosine,0,1))
        purity=float(np.clip(a.peak_purity,0,1))
        ratio=float(np.clip(a.isotope_ratio_quality,0,1))
        scan_support=float(np.clip(a.support_scans/10.0,0,1))
        evidence=1.0 if a.evidence_pass else 0.0
        a.raw_ms1_score=raw
        physics=(0.60*raw + 12.0*prob + 9.0*iso + 8.0*purity
                 + 5.0*scan_support + 6.0*ratio + 12.0*evidence)
        model=(44.0 + 40.0*prob + 5.0*iso + 2.0*purity
               - 30.0*(1.0-iso))
        a.score_mass_offset_ppm=float(mass_offset)
        a.score_physics_raw=0.60*raw
        a.score_physics_model=12.0*prob
        a.score_physics_isotope=9.0*iso
        a.score_physics_purity=8.0*purity
        a.score_physics_scans=5.0*scan_support
        a.score_physics_ratio=6.0*ratio
        a.score_physics_evidence=12.0*evidence
        a.score_physics_total=float(physics)
        a.score_model_base=44.0
        a.score_model_probability=40.0*prob
        a.score_model_isotope=5.0*iso
        a.score_model_purity=2.0*purity
        a.score_model_isotope_penalty=-30.0*(1.0-iso)
        a.score_model_total=float(model)
        a.score_winning_channel='five_components'
        a.score_competition_note=str(a.competition_status)
        a.score=float(np.clip(a.mass_score+a.isotope_spacing_score+
                              a.isotope_pattern_score+a.chrom_score+
                              a.signal_score,0,100))
        # Competition/alias ambiguity is expressed as a score penalty rather
        # than a second hidden user-selectable filtering threshold.
        # Competition is reported as evidence metadata; no hidden 79-point cap.
        from .glycan_ms1_evidence import PEAK_SUPPORT_REASONS, WEAK_PEAK_SUPPORT
        needs_isotope_review = (
            a.ms1_admission_reason == WEAK_PEAK_SUPPORT
            or (a.ms1_admission_reason in PEAK_SUPPORT_REASONS
                and a.near_mass_exclude_ions != '[]')
        )
        a.acceptance_status='Accepted' if a.score>=cutoff and not needs_isotope_review else 'Review'
        if a.ms1_admission_reason:
            a.confidence=('High' if a.score>=80 and a.strict_ms1_evidence_pass
                          else 'Medium' if a.acceptance_status=='Accepted' else 'Low')
        else:
            a.confidence='High' if a.acceptance_status=='Accepted' else 'Medium'
        a.score_version=('five_components_25_20_25_20_10_glycan_ms1_coverage_v1'
                         if a.ms1_admission_reason else
                         'five_components_25_20_25_20_10_gg_scan_peak_test_v2')
        a.calibration_status=(str(a.calibration_status)+
           f'; v0.81 mass scoring offset={mass_offset:+.3f}ppm; model and MS1 evidence').strip('; ')
    return cands

def write_csv(cands,path):
    rows=[asdict(x) for x in cands]
    if not rows:return
    with open(path,'w',newline='',encoding='utf-8-sig') as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys()); w.writeheader(); w.writerows(rows)
