"""RNA identity guards on measured spectra; no integration or score changes.

An extraction-window centroid is not proof of an independent spectral peak.
Repeated resolved peaks and explicit lower-mass isotope competition are checked
before RNA assignment. Unresolved overlap is withheld, never subtracted or
automatically transferred to the lower-mass library code.
"""
import csv
import math
import re
import numpy as np
from scipy.signal import find_peaks, peak_prominences

PROTON = 1.007276466621
# Exact shifts and heavy/light abundance ratios. Enumerate nominal M+1/M+2,
# including mixed substitutions; no sample/code/RT-specific constants.
ISOTOPES = {
    'C': ((1, 1.00335483507, .0107/.9893),),
    'H': ((1, 1.00627674589, .000115/.999885),),
    'N': ((1, .99703489445, .00364/.99636),),
    'O': ((1, 1.00421713693, .00038/.99757), (2, 2.00424499329, .00205/.99757)),
    'S': ((1, .9993877354, .0075/.9499), (2, 1.9957958296, .0425/.9499)),
}


def isotope_states(formula):
    counts = {e: int(n or 1) for e,n in re.findall(r'([A-Z][a-z]*)(\d*)', str(formula))}
    states = []
    singles = []
    for element, alternatives in ISOTOPES.items():
        n = counts.get(element, 0)
        for nominal, shift, abundance in alternatives:
            if n:
                states.append((nominal, shift, n*abundance, element))
                if nominal == 1: singles.append((element, shift, abundance, n))
    for i, (e, shift, ratio, n) in enumerate(singles):
        if n >= 2: states.append((2, 2*shift, math.comb(n,2)*ratio**2, e+'2'))
        for f, other_shift, other_ratio, m in singles[i+1:]:
            states.append((2, shift+other_shift, n*m*ratio*other_ratio, e+'+'+f))
    return [dict(order=k, shift=s, ratio=r, isotope=name) for k,s,r,name in states if r>=1e-5]


def load_competitor_library(path):
    with open(path, encoding='utf-8-sig', newline='') as handle:
        return [dict(code=r['RNA Code'], mass=float(r['Neutral Mass']),
                     product=float(r['Product m/z']), formula=r['RNA Formula'],
                     product_formula=r['Product Formula']) for r in csv.DictReader(handle)]


def competitors(library, target, product=False, charges=(1,2,3), ppm=10.):
    out=[]; seen=set()
    for row in library:
        for z in ((1,) if product else charges):
            mono=row['product'] if product else row['mass']/z+PROTON
            if mono>=target: continue
            formula=row['product_formula'] if product else row['formula']
            states=isotope_states(formula)
            for state in states:
                isotope_mz=mono+state['shift']/z
                # A proximity screen only, not a claim of interference.
                if abs(isotope_mz-target)>max(.04/z, 4*target*ppm*1e-6): continue
                key=(round(mono,8),z,state['isotope'])
                if key in seen:continue
                seen.add(key)
                nominal_ratio=sum(s['ratio'] for s in states if s['order']==state['order'])
                out.append(dict(row, charge=z, mono=mono, isotope_mz=isotope_mz,
                                nominal_ratio=nominal_ratio, **state))
                if product:
                    shifts=[0.]+[s['shift'] for s in isotope_states(row['formula']) if s['order']>=state['order']]
                    out[-1]['admitted_precursor_masses']=tuple(sorted({(row['mass']+s)/q+PROTON for q in (1,2,3) for s in shifts}))
    return out


def window_sum(mz, intensity, target, ppm):
    a,b=np.searchsorted(mz,[target*(1-ppm*1e-6),target*(1+ppm*1e-6)],side='left')
    b=int(np.searchsorted(mz,target*(1+ppm*1e-6),side='right'))
    return float(np.sum(intensity[int(a):b]))


def spectral_peak(mz, intensity, target, ppm, profile=True, min_prominence_fraction=.20):
    """Return an actual peak, with >=20% spectral prominence for profile data.

    Centroid spectra already represent peak apices; do not infer local maxima
    by comparing intensities of adjacent *different* centroided ions.
    """
    mz=np.asarray(mz); intensity=np.asarray(intensity)
    radius=max(.05, target*ppm*6e-6)
    lo,hi=np.searchsorted(mz,[target-radius,target+radius])
    x=mz[lo:hi];y=intensity[lo:hi]
    empty=dict(present=False, mz=np.nan, height=0., prominence_fraction=0.)
    if not len(x):return empty
    if not profile:
        ids=np.flatnonzero((abs(x-target)<=target*ppm*1e-6)&(y>0))
        if not len(ids):return empty
        k=int(ids[np.argmax(y[ids])]);return dict(present=True,mz=float(x[k]),height=float(y[k]),prominence_fraction=1.)
    ids,_=find_peaks(y)
    ids=ids[abs(x[ids]-target)<=target*ppm*1e-6]
    if not len(ids):return empty
    prominence=peak_prominences(y,ids)[0]
    fraction=np.divide(prominence,y[ids],out=np.zeros(len(ids)),where=y[ids]>0)
    valid=np.flatnonzero((fraction>0)&(fraction>=float(min_prominence_fraction)))
    k=int(valid[np.argmax(y[ids[valid]])]) if len(valid) else int(np.argmax(y[ids]))
    p=int(ids[k])
    return dict(present=bool(fraction[k]>0 and fraction[k]>=float(min_prominence_fraction)),mz=float(x[p]),height=float(y[p]),prominence_fraction=float(fraction[k]))


def scan_evidence(mz,y,target,ppm,candidates,profile=True):
    peak=spectral_peak(mz,y,target,ppm,profile)
    signal=window_sum(mz,y,target,ppm)
    aliases=[]
    for c in candidates:
        mono_signal=window_sum(mz,y,c['mono'],ppm)
        if mono_signal<=signal or mono_signal<=0:continue
        iso_signal=window_sum(mz,y,c['isotope_mz'],ppm)
        if iso_signal<=0:continue
        if iso_signal/mono_signal>5*c['nominal_ratio']:continue
        lower=spectral_peak(mz,y,c['mono'],ppm,profile)
        iso=spectral_peak(mz,y,c['isotope_mz'],ppm,profile)
        if not lower['present'] or not iso['present']:continue
        shared=peak['present'] and abs(peak['mz']-iso['mz'])<1e-7
        tail=not peak['present'] and signal>0 and iso_signal>signal
        if shared or tail:
            aliases.append(dict(code=c['code'],charge=c['charge'],isotope=c['isotope'],
                                mono=c['mono'],isotope_mz=c['isotope_mz'],
                                kind='shared isotope apex' if shared else 'isotope flank without resolved target apex',
                                mono_signal=mono_signal,isotope_signal=iso_signal))
    return dict(peak=peak,signal=signal,aliases=aliases)


def precursor_evidence(scans,target,apex,start,end,candidates,ppm=10.):
    selected=[s for s in scans if start-1e-8<=s[0]<=end+1e-8]
    records=[dict(rt=float(t),**scan_evidence(mz,y,target,ppm,candidates,profile))
             for t,mz,y,profile in selected]
    if not records:return dict(rna_ms1_spectral_pass=False,rna_ms1_spectral_peak_scans=0,
        rna_isotope_competition_pass=False,rna_isotope_competitor='',rna_isotope_reason='no MS1 scans in lobe'),records
    peak_scans=sum(r['peak']['present'] for r in records)
    conflicts=[]
    for c in candidates:
        events=[r for r in records if any(a['mono']==c['mono'] and a['isotope']==c['isotope'] for a in r['aliases'])]
        if len(events)<3:continue
        high=np.array([r['signal'] for r in records]);low=np.array([window_sum(mz,y,c['mono'],ppm) for _,mz,y,_ in selected])
        corr=float(np.corrcoef(high,low)[0,1]) if np.std(high)>0 and np.std(low)>0 and len(high)>=3 else 0.
        if np.isfinite(corr) and corr>=.90:conflicts.append((c,corr,len(events)))
    spectral_pass=peak_scans>=3
    competition_pass=not conflicts
    reason='repeated resolved precursor peaks; no demonstrated M+1/M+2 alias'
    if not spectral_pass:reason='fewer than 3 resolved precursor mass peaks in the lobe'
    if conflicts:reason='coeluting lower-mass isotope shares or contaminates unresolved target peak'
    return dict(rna_ms1_spectral_pass=spectral_pass,rna_ms1_spectral_peak_scans=int(peak_scans),
                rna_isotope_competition_pass=competition_pass,
                rna_isotope_competitor='; '.join('%s(z%d) %s r=%.3f n=%d'%(c['code'],c['charge'],c['isotope'],r,n) for c,r,n in conflicts),rna_isotope_reason=reason),records


def product_scan_evidence(scan,target,candidates,ppm=20.,relative=.001,precursor_ppm=20.):
    # Only competing nucleosides admitted by the actual isolation/selection
    # metadata may explain an MS2 isotope. The measured lower fragment is also
    # required; library membership alone is not evidence of its presence.
    eligible=[]
    for c in candidates:
        # A precursor's heavy isotopologue can enter a DIA window even when
        # its monoisotopic precursor lies just outside that window.
        masses=c.get('admitted_precursor_masses')
        if masses is None:
            shifts=[0.]+[s['shift'] for s in isotope_states(c['formula']) if s['order']>=c['order']]
            masses=[(c['mass']+s)/z+PROTON for z in (1,2,3) for s in shifts]
        if scan.isolation_lower is not None and scan.isolation_upper is not None:
            ok=any(scan.isolation_lower<=m<=scan.isolation_upper for m in masses)
        else:
            ok=scan.precursor_mz is not None and any(abs(scan.precursor_mz-m)<=m*float(precursor_ppm)*1e-6 for m in masses)
        if ok:eligible.append(c)
    evidence=scan_evidence(scan.mz,scan.intensity,target,ppm,eligible,scan.is_profile)
    y=np.asarray(scan.intensity);mz=np.asarray(scan.mz)
    if len(y):
        k=int(np.argmax(y));ref=window_sum(mz,y,float(mz[k]),ppm) if scan.is_profile else float(y[k])
    else:ref=0.
    above=bool(evidence['signal']>0 and evidence['signal']>ref*max(.001,float(relative)))
    evidence['relative_pass']=above
    evidence['pass']=bool(above and evidence['peak']['present'] and not evidence['aliases'])
    evidence['shape_signal']=evidence['signal'] if above and not evidence['aliases'] else 0.
    return evidence
