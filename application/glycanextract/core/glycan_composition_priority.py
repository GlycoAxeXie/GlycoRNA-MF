"""Conservative N-glycan composition tiebreak; never a score or admission gate.

Composition compatibility does not identify topology, linkage or species.
Unknown notation receives no prior. No library records are changed.
Reference: Essentials of Glycobiology, 4th ed., N-Glycans (NBK579964).
"""
import re
from functools import lru_cache


@lru_cache(maxsize=4096)
def composition_prior(composition):
    """Return (priority, explanation); uncommon compositions remain candidates.

    Only explicit H/N/F/A/G counts are interpreted (A=Neu5Ac, G=Neu5Gc).
    A missing N core or unusual decoration lowers a *tie* preference only.
    Neu5Gc is treated symmetrically with Neu5Ac: species is not inferred.
    """
    text=str(composition or '').strip()
    parts=re.findall(r'([HNFAG])(\d+)',text)
    if not parts or ''.join(a+b for a,b in parts)!=text or len({a for a,b in parts})!=len(parts):
        return None,'uninterpreted composition: original priority retained'
    counts={a:int(b) for a,b in parts}
    h,n,f,a,g=(counts.get(k,0) for k in 'HNFAG')
    s=a+g
    if h<3 or n<2:return 0,'not compatible with the conventional H3N2 N-glycan core'
    if n==2:
        if 5<=h<=9 and f==0 and s==0:return 1,'compatible with common oligomannose composition'
        return 0,'processed/truncated or unusually decorated core-only composition'
    # Standard LacNAc elongation adds one H and one N; a bisecting N
    # can raise N without adding a terminal H. Branch numbers/topology are
    # intentionally not assigned from composition alone.
    branches=n-2
    decorations=(f<=branches+1 and s<=min(max(h-3,0),branches))
    complex_like=(3<=h<=n+1)
    hybrid_like=(n in (3,4) and 5<=h<=7)
    if decorations and (complex_like or hybrid_like):
        return 1,'compatible with common complex/hybrid composition and decorations'
    return 0,'unusual extension or decoration combination; not excluded'


def prefer_parent_on_tie(parent,child,parent_quality,child_quality):
    """Scientific quality tuple wins first; biology replaces input-order tie only.

    parent_quality and child_quality contain *all* original non-index evidence.
    A strict tie avoids introducing an arbitrary closeness threshold. The
    caller is already inside demonstrated shared-source ownership planning;
    mass-fit distance and independent-centroid guards still run unchanged.
    """
    if parent_quality!=child_quality:return None
    # A tie in the old sort tuple alone cannot erase richer independent
    # MS1/isotope evidence stored on either feature. Any differing evidence
    # leaves the original decision untouched, with no new cutoff or weight.
    evidence_fields=('support_scans','evidence_pass','mass_score',
        'isotope_spacing_score','isotope_pattern_score','chrom_score','signal_score',
        'score','raw_ms1_score','isotope_corr_m1','isotope_corr_m2','isotope_corr_m3',
        'isotope_ratio_quality','isotope_apex_quality','centroid_spacing_quality',
        'pre_isotope_ratio','pre_isotope_corr','peak_purity','snr')
    for field in evidence_fields:
        if parent.get(field)!=child.get(field):return None
    a,ar=composition_prior(parent.get('glycan_composition',''))
    b,br=composition_prior(child.get('glycan_composition',''))
    if a is None or b is None or a==b:return None
    return a>b
