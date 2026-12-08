"""RNA-only chromatographic identity and MS2 rules; no integration formulas."""
import math
import json
import re
import numpy as np
import pandas as pd


def candidate_rna_mask(df):
    """Require both a matched MS2 and a qualified diagnostic product.

    New runs carry strict single-scan mass/intensity/independence evidence.
    Existing result files retain compatibility through their diagnostic count;
    rerun source data to apply the new single-scan criterion to legacy results.
    """
    count=(pd.to_numeric(df['rna_ms2_matched_scans'],errors='coerce')
           if 'rna_ms2_matched_scans' in df else pd.Series(0.,index=df.index))
    if 'rna_qualified_diagnostic_found' in df:
        diagnostic=df['rna_qualified_diagnostic_found'].fillna(False).astype(bool)
    else:
        diagnostic=pd.to_numeric(df.get('rna_diagnostic_peak_count',pd.Series(0.,index=df.index)),errors='coerce').fillna(0).gt(0)
    diagnostic_count=pd.to_numeric(df.get('rna_diagnostic_peak_count',pd.Series(0.,index=df.index)),errors='coerce').fillna(0)
    return count.fillna(0).gt(0)&diagnostic&diagnostic_count.gt(0)


def confirmed_rna_mask(df):
    """Only independently assigned RNA may reach quantitation and abundance.

    MS2-scan-supported unresolved hypotheses remain visible in Final as candidates
    with blank quantitation. Missing identity metadata fails closed.
    """
    if 'rna_assignment' not in df:return pd.Series(False,index=df.index,dtype=bool)
    passed=df['rna_assignment'].fillna('').astype(str).str.startswith('Assigned by diagnostic MS2')
    if 'rna_diagnostic_peak_count' in df:
        passed &= pd.to_numeric(df.rna_diagnostic_peak_count,errors='coerce').fillna(0).gt(0)
    else:passed &= False
    for guard in ('rna_ms1_identity_pass','rna_ms1_spectral_pass','rna_isotope_competition_pass','rna_ms2_shape_pass','rna_ms1_quality_pass'):
        if guard in df:passed &= df[guard].fillna(False).astype(bool)
        else:passed &= False
    return passed


def primary_subtype(value):
    return re.split(r'[/／]', str(value).strip(), maxsplit=1)[0].strip()


def display_code(row):
    code = str(row.get('code', ''))
    assignment = row.get('rna_assignment', '')
    if assignment in ('Ambiguous', 'Unresolved'):
        return str(row.get('rna_possible_codes', code)) + ' (Candidate)'
    return code


def _center(row):
    # Test the detected MS1 lobes before a quantifier's wider re-apex window:
    # that window can otherwise move a weaker distinct peak onto its neighbour.
    return float(row['rt'])


def consolidate_peaks(df, mzml=None, ppm=10., valley_fraction=.75, rebound=.20, canonical_ms1=False,
                      rt_min=None,rt_max=None,mz_min=None,mz_max=None):
    """One representation per code/charge/measured lobe, not one per code.

    Isobaric codes share a lobe ID but remain available until MS2 assignment.
    A new lobe needs a measured valley and renewed rise. No volumes are summed.
    """
    if df.empty:
        return df.copy()
    result = df.copy().reset_index(drop=True)
    mass_error = pd.to_numeric(result['ppm'], errors='coerce')
    result = result.loc[mass_error.abs().le(float(ppm))].copy()
    if result.empty:
        return result
    grouped = list(result.groupby(['source_file', 'charge', 'theoretical_mz'], sort=False, dropna=False))
    targets = np.asarray(sorted({float(k[2]) for k, _ in grouped}))
    profiles = {float(t): [] for t in targets}
    times = []
    if mzml:
        from .mzml import iter_ms1
        tol = targets * float(ppm) * 1e-6
        for t, mz, intensity in iter_ms1(mzml):
            if rt_min is not None and t<rt_min:continue
            if rt_max is not None and t>rt_max:continue
            a=0 if mz_min is None else int(np.searchsorted(mz,mz_min,'left'))
            b=len(mz) if mz_max is None else int(np.searchsorted(mz,mz_max,'right'))
            mz=mz[a:b];intensity=intensity[a:b]
            times.append(t)
            lo = np.searchsorted(mz, np.nextafter(targets - tol, -np.inf), 'left')
            hi = np.searchsorted(mz, np.nextafter(targets + tol, np.inf), 'right')
            for j, target in enumerate(targets):
                profiles[float(target)].append(float(intensity[lo[j]:hi[j]].sum()))
    times = np.asarray(times)
    fields = ['rt','quant_apex_rt','quant_height','height','volume','peak_area','ppm',
              'peak_start_rt','peak_end_rt','quant_rt_start','quant_rt_end']
    rows = result[[k for k in fields if k in result]].to_dict('index')
    centers = {i:_center(row) for i,row in rows.items()}
    points = {}
    if len(times):
        ids = list(rows)
        x = np.asarray([centers[i] for i in ids])
        hi = np.clip(np.searchsorted(times,x),0,len(times)-1)
        lo = np.maximum(hi-1,0)
        nearest = np.where(abs(times[lo]-x)<=abs(times[hi]-x),lo,hi)
        points = dict(zip(ids,map(int,nearest)))
    keep = []
    for key, group in grouped:
        trace = np.asarray(profiles[float(key[2])])
        from scipy.ndimage import gaussian_filter1d
        shape=gaussian_filter1d(trace,1.) if len(trace) else trace
        def point(i):
            return points[i] if len(times) else 0
        def quality(i):
            row = rows[i]
            measured = trace[point(i)] if len(trace) else float(row.get('quant_height', row['height']))
            positive = all(float(row.get(k, 0)) > 0 for k in ('height', 'volume', 'peak_area'))
            return (positive, measured, float(row.get('quant_height', 0)), float(row['height']), -abs(float(row['ppm'])))
        clusters = []
        for i in sorted(group.index, key=lambda i: (centers[i], i)):
            if not clusters:
                clusters.append([i])
                continue
            champion = max(clusters[-1], key=quality)
            a, b = rows[champion], rows[i]
            ta, tb = _center(a), _center(b)
            overlap = min(float(a['peak_end_rt']), float(b['peak_end_rt'])) - max(float(a['peak_start_rt']), float(b['peak_start_rt']))
            same = False
            if canonical_ms1:
                same = ta == tb
            elif len(times):
                ia, ib = sorted((point(champion), point(i)))
                lower = min(float(shape[ia]), float(shape[ib]))
                if lower > 0:
                    valley = float(shape[ia:ib + 1].min())
                    same = ia == ib or valley > valley_fraction * lower or lower - valley < rebound * lower
            else:
                # Offline exports cannot invent a peak merge from RT distance.
                same = ta == tb and all(a.get(k) == b.get(k) for k in ('quant_rt_start', 'quant_rt_end'))
            if same:
                clusters[-1].append(i)
            else:
                clusters.append([i])
        apices=[]
        for indices in clusters:
            canonical=max(indices,key=quality)
            lo=max(0,min(point(i) for i in indices)-(0 if canonical_ms1 else 1)) if len(times) else 0
            hi=min(len(shape),max(point(i) for i in indices)+(1 if canonical_ms1 else 2)) if len(times) else 0
            apices.append(lo+int(np.argmax(shape[lo:hi])) if hi>lo else point(canonical))
        # Separate actual lobes have different apices; a shared plateau is one.
        for number, indices in enumerate(clusters):
            members = result.loc[indices]
            lobe = repr(key) + ':' + str(apices[number])
            canonical = max(indices, key=quality)
            apex = float(times[apices[number]]) if len(times) else centers[canonical]
            if len(times):
                from .pipeline import _peak_bounds
                unique=np.unique(apices)
                left,right=_peak_bounds(shape,unique,apices[number],times)
            for _, code_group in members.groupby('code', sort=False):
                chosen = max(code_group.index, key=quality)
                result.at[chosen, 'rna_lobe_id'] = lobe
                result.at[chosen, 'rna_apex_rt'] = apex
                if len(times):
                    result.at[chosen,'peak_start_rt']=float(times[left])
                    result.at[chosen,'peak_end_rt']=float(times[right])
                    result.at[chosen,'peak_width_min']=float(times[right]-times[left])
                keep.append(chosen)
    output = result.loc[keep].sort_values('rt', kind='stable').reset_index(drop=True)
    # A new table invalidates the old exact-quant-identity cache.
    output.attrs.pop('rna_quant_consolidated', None)
    return output


def apply_ms2_score(df):
    """A matched scan gives sqrt; zero scans halves the ORIGINAL score once."""
    result = df.copy()
    raw = pd.to_numeric(result.get('ms1_raw_score', result['score']), errors='raise')
    count = pd.to_numeric(result['rna_ms2_matched_scans'], errors='raise').fillna(0).astype(int)
    result['ms1_raw_score'] = raw
    result['score'] = raw.where(count.gt(0), raw / 2.)
    result['acceptance_status']=np.where(result['score']>=80.,'Accepted','Review')
    result['confidence']=np.where(result['score']>=80.,'High',np.where(result['score']>=65.,'Medium','Low'))
    result['ms2_matched_scans'] = count
    result['ms2_evidence_loaded'] = True
    return result


def expand_isomer_hypotheses(df):
    """Restore source hypotheses when MS2 is reloaded or its mode changes."""
    if 'rna_isomer_hypotheses' not in df:return df.copy()
    rows=[]
    for _,row in df.iterrows():
        payload=row.get('rna_isomer_hypotheses','')
        try:items=json.loads(payload) if isinstance(payload,str) and payload else []
        except (ValueError,TypeError):items=[]
        if not items:
            rows.append(row.to_dict());continue
        for original in items:
            item=row.to_dict();item.update(original)
            item['rna_assignment']='Assigned';item['rna_possible_codes']=str(item['code'])
            item.pop('rna_isomer_hypotheses',None)
            rows.append(item)
    return pd.DataFrame(rows).reset_index(drop=True)


def resolve_isomers(df,prefer_m_c=False):
    """Assign only unique diagnostic products; preserve ambiguity as ONE signal.

    The lobe IDs come from the measured MS1 trace, not an RT rounding window.
    Formula agreement is required; merely near-isobaric compositions are kept.
    """
    result = df.copy().reset_index(drop=True)
    if result.empty:
        return result
    if 'rna_assignment' not in result:result['rna_assignment'] = 'Assigned'
    if 'rna_possible_codes' not in result:result['rna_possible_codes'] = result['code'].astype(str)
    if 'rna_lobe_id' not in result:
        return result  # Legacy files need real XIC evaluation first.
    from .pipeline import _formula_composition
    def formula(text):
        try:
            return repr(sorted(_formula_composition(str(text)).items()))
        except (ValueError, TypeError, AttributeError):
            return str(text)
    result['_rna_formula_key'] = result['rna_formula'].map(formula)
    shape_mode='rna_ms2_shape_pass' in result
    if shape_mode:
        isotope=pd.to_numeric(result.get('rna_ms1_identity_cosine',result.get('isotope_cosine',pd.Series(0.,index=result.index))),errors='coerce').fillna(0.)
        threshold=pd.to_numeric(result.get('rna_min_isotope_cosine_for_assignment',pd.Series(.90,index=result.index)),errors='coerce').fillna(.90)
        mass=pd.to_numeric(result['ppm'],errors='coerce').abs()
        tolerance=pd.to_numeric(result.get('extraction_ppm',pd.Series(10.,index=result.index)),errors='coerce').fillna(10.)
        result['rna_ms1_identity_pass']=mass.le(tolerance)
        for guard in ('rna_ms1_spectral_pass','rna_isotope_competition_pass','rna_ms1_quality_pass'):
            if guard in result:result['rna_ms1_identity_pass'] &= result[guard].fillna(False).astype(bool)
        result['rna_identity_rejection_reason']=np.where(~result.rna_ms1_identity_pass,'MS1 mass/isotope evidence fails identity guard',np.where(~result.rna_ms2_shape_pass.fillna(False).astype(bool),result.get('rna_ms2_shape_reason','no coeluting diagnostic product'),'all configured identity checks pass'))
        if 'rna_isotope_reason' in result:
            failed=~result.rna_ms1_spectral_pass.fillna(False).astype(bool) | ~result.rna_isotope_competition_pass.fillna(False).astype(bool)
            result.loc[failed,'rna_identity_rejection_reason']=result.loc[failed,'rna_isotope_reason']
        if 'rna_ms1_quality_pass' in result:
            failed=~result.rna_ms1_quality_pass.fillna(False).astype(bool)
            reasons=result.get('rna_ms1_quality_reason',pd.Series('MS1 isotope/signal evidence fails quality guard',index=result.index))
            result.loc[failed,'rna_identity_rejection_reason']=reasons.loc[failed]

    # Compare each product only against ITSELF across RT lobes in the same
    # sample/precursor family. Different products' absolute intensities are
    # never compared. Shared products cannot discriminate structural names.
    result['rna_ms2_rt_support']=0.
    if 'rna_diagnostic_max_intensity' in result:
        families=['source_file','charge','_rna_formula_key','code']
        values=pd.to_numeric(result['rna_diagnostic_max_intensity'],errors='coerce').fillna(0.)
        maximum=values.groupby([result[k] for k in families],dropna=False).transform('max')
        result['rna_ms2_rt_support']=values.div(maximum.where(maximum>0)).fillna(0.)
    # Compete near masses only when their measured precursor windows overlap
    # AND their measured peak intervals/apices indicate the same MS1 signal.
    # Distinct resolved precursor masses (including C/U) remain independent.
    parent=list(range(len(result)))
    def root(i):
        while parent[i]!=i:
            parent[i]=parent[parent[i]];i=parent[i]
        return i
    for _,members in result.groupby(['source_file','charge'],sort=False,dropna=False):
        ids=list(members.index)
        # Numerical prefilter only: visit the same potentially matching pairs
        # in original order. Far m/z pairs cannot satisfy same_mass; exact
        # lobe/formula pairs are always included regardless of mass.
        mass=members['observed_mz'].to_numpy(dtype=float)
        tol=members.get('extraction_ppm',pd.Series(10.,index=members.index)).to_numpy(dtype=float)
        lobes=members['rna_lobe_id'].to_numpy();formulas=members['_rna_formula_key'].to_numpy()
        for n,i in enumerate(ids):
            a=result.loc[i]
            other=np.arange(n+1,len(ids))
            near=np.abs(mass[other]-mass[n])<=np.minimum(mass[other],mass[n])*np.minimum(tol[other],tol[n])*1e-6
            exact=(lobes[other]==lobes[n]) & (formulas[other]==formulas[n])
            for position in other[near|exact]:
                j=ids[int(position)]
                b=result.loc[j]
                if str(a.code)==str(b.code):continue
                exact=(a.rna_lobe_id==b.rna_lobe_id and a._rna_formula_key==b._rna_formula_key)
                tolerance=min(float(a.get('extraction_ppm',10)),float(b.get('extraction_ppm',10)))
                same_mass=abs(float(a.observed_mz)-float(b.observed_mz))<=min(float(a.observed_mz),float(b.observed_mz))*tolerance*1e-6
                al,ar=float(a.peak_start_rt),float(a.peak_end_rt)
                bl,br=float(b.peak_start_rt),float(b.peak_end_rt)
                same_peak=(min(ar,br)>max(al,bl) and abs(_center(a)-_center(b))<=.5*min(ar-al,br-bl))
                if exact or (same_mass and same_peak):parent[root(j)]=root(i)
    result['_rna_collision']=[root(i) for i in range(len(result))]
    kept = []
    for _, group in result.groupby('_rna_collision',sort=False):
        if 'rna_library_order' in group:group=group.sort_values('rna_library_order',kind='stable')
        codes = list(dict.fromkeys(group.code.astype(str)))
        if len(codes) == 1:
            if shape_mode:
                for i,row in group.iterrows():
                    passed=bool(row.rna_ms1_identity_pass) and bool(row.rna_ms2_shape_pass) and float(row.rna_diagnostic_peak_count)>0
                    result.at[i,'rna_assignment']='Assigned by diagnostic MS2 nearest scan' if passed else 'Unresolved'
                    result.at[i,'rna_possible_codes']=str(row.code)
                    if not passed:
                        result.at[i,'acceptance_status']='Review';result.at[i,'confidence']='RNA identity unconfirmed'
            kept.extend(group.index)
            continue
        fields=('code','rt','observed_mz','ppm','height','quant_height','volume','peak_area',
                'peak_start_rt','peak_end_rt','quant_rt_start','quant_rt_end','quant_apex_rt',
                'rna_apex_rt','score','ms1_raw_score','rna_library_order','rna_subtype','rna_composition','rna_formula')
        hypotheses=group[[f for f in fields if f in group]].to_dict('records')
        positive = group.loc[pd.to_numeric(group.rna_diagnostic_peak_count).gt(0)]
        shape_mode='rna_ms2_shape_pass' in group
        if shape_mode:
            # Diagnostic coelution cannot override a mismatched MS1 envelope.
            # This identity guard does not alter/export-filter the MS1 score.
            isotope=pd.to_numeric(group.get('isotope_cosine',pd.Series(0.,index=group.index)),errors='coerce').fillna(0.)
            threshold=pd.to_numeric(group.get('rna_min_isotope_cosine_for_assignment',pd.Series(.90,index=group.index)),errors='coerce').fillna(.90)
            positive=positive.loc[positive.rna_ms2_shape_pass.fillna(False).astype(bool) & positive.rna_ms1_identity_pass.fillna(False).astype(bool)]

        supported = list(dict.fromkeys(positive.code.astype(str)))
        ms1_candidates=group.loc[candidate_rna_mask(group)]
        pool = positive if len(positive) else ms1_candidates if len(ms1_candidates) else group
        if len(positive):codes=list(dict.fromkeys(positive.code.astype(str)))
        elif len(ms1_candidates):codes=list(dict.fromkeys(ms1_candidates.code.astype(str)))
        rt_assigned=False
        if len(positive)>1 and 'rna_product_theoretical_mz' in positive:
            # Only nonshared product targets carry identity information.
            ranked=positive.sort_values('rna_ms2_rt_support',ascending=False,kind='stable')
            best=ranked.iloc[0];other=ranked.iloc[1:]
            product=float(best.rna_product_theoretical_mz)
            unique=all(abs(product-float(v))>max(product,float(v))*20e-6
                       for v in other.rna_product_theoretical_mz)
            best_support=float(best.rna_ms2_rt_support)
            runner=float(other.rna_ms2_rt_support.max())
            if unique and best_support>0 and best_support>=2*runner:
                pool=ranked.iloc[:1];supported=[str(best.code)];rt_assigned=True
        chosen = pool.sort_values(['quant_height', 'height'], ascending=False, kind='stable').index[0]
        # Preserve the library's methylcytidine name for either spelling.
        # Independent Cm evidence and all other identities stay native.
        methyl_c = next((name for name in ('m#C', 'mC')
                         if set(codes)=={name,'Cm'}), None)
        ambiguous_m_c = (prefer_m_c and methyl_c is not None and len(codes)==2
                         and set(supported)=={methyl_c,'Cm'} and not rt_assigned)
        if ambiguous_m_c:
            chosen = positive.loc[positive.code.eq(methyl_c)].index[0]
            supported = [methyl_c]
        result.at[chosen,'rna_isomer_hypotheses']=json.dumps(hypotheses,ensure_ascii=False)
        if len(supported) == 1:
            result.at[chosen,'rna_possible_codes']=str(result.at[chosen,'code'])
            result.at[chosen, 'rna_assignment'] = ('Assigned by diagnostic MS2 nearest scan' if shape_mode else 'Assigned by diagnostic MS2 RT distribution' if rt_assigned else 'Assigned by diagnostic MS2')
        else:
            result.at[chosen, 'rna_assignment'] = 'Ambiguous' if supported else 'Unresolved'
            result.at[chosen,'acceptance_status']='Ambiguous'
            result.at[chosen,'confidence']=result.at[chosen,'rna_assignment']
            result.at[chosen, 'rna_possible_codes'] = '/'.join(codes)
            result.at[chosen, 'rna_subtype'] = primary_subtype(result.at[chosen,'rna_subtype'])
            # Keep only the representative candidate's diagnostic evidence.
            # Ambiguity is recorded in possible_codes, never as multiple RNA
            # diagnostic targets in one result row.
        kept.append(chosen)
    return result.loc[kept].drop(columns=['_rna_formula_key','_rna_collision']).sort_values('rt', kind='stable').reset_index(drop=True)


class PeakScanView:
    """Restrict native precursor/window matching to this feature and charge."""
    def __init__(self, index, row):
        self.index = index
        self.charge = int(row['charge'])
        self.start = float(row.get('peak_start_rt', row.get('quant_rt_start', -np.inf)))
        self.end = float(row.get('peak_end_rt', row.get('quant_rt_end', np.inf)))
        if not np.isfinite(self.start) or not np.isfinite(self.end) or self.end <= self.start:
            self.start, self.end = -np.inf, np.inf

    def for_feature(self, rt, mz, mode, window, ppm):
        return [s for s in self.index.for_feature(rt,mz,mode,window,ppm)
                if (mode != 'DDA' or s.selected_charge in (None, self.charge))]

