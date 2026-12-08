"""Small, evidence-supported RNA rescue; no code/RT-specific exceptions."""
import math
from .rna_weighted_mass import feature_product


def weak_product_support(eligible,checks,nearest,apex,start,end,ppm,method,mode='DDA'):
    """One selected scan suffices at 0.1%; no 2-second or repeat-count gate."""
    if not method.get('rna_weak_peak_rescue',True) or nearest is None:return None
    if not float(start)<=float(nearest.rt)<=float(end):return None
    if str(mode).upper()=='DIA':
        # Weak-support handling may not bypass the feature-level mass criterion.
        # Reuse the same-window, same-MS1-lobe weighted calculation as the primary
        # DIA path; one in-tolerance scan cannot rescue an out-of-tolerance lobe.
        evidence=feature_product(eligible,checks,nearest,start,end,float(ppm))
        if not evidence['passed']:return None
    else:
        # Preserve the established DDA nearest-spectrum weak-support behavior.
        good=[i for i,(scan,e) in enumerate(zip(eligible,checks)) if scan is nearest
              and e['present'] and not e['aliases'] and e['relative_intensity']>.001
              and math.isfinite(e['error_ppm']) and abs(e['error_ppm'])<=float(ppm)]
        if not good:return None
        i=good[0]
        evidence=feature_product([nearest],[dict(checks[i],pass_without_mass=True)],nearest,nearest.rt,nearest.rt,float(ppm))
        if not evidence['passed']:return None
    evidence.update(weak_support=True,anchor_rt=nearest.rt,anchor_id=nearest.native_id,
                    reason='selected diagnostic MS2 exceeds 0.1% and passes configured ppm; one scan suffices')
    return evidence


def weak_shape_support(previous,t,y,ft,fy,apex,start,end,method):
    """Relax correlation only; keep the native background/core/tail checks."""
    if previous['rna_peak_shape_pass']:return previous
    if previous['rna_peak_shape_reason']!='unshifted diagnostic and MS1 chromatographic peak shapes disagree':return previous
    from .rna_peak_ownership import peak_ownership
    limit=float(method.get('rna_weak_min_peak_shape_correlation',.4))
    if not math.isfinite(limit) or not 0<limit<=1:
        raise ValueError('Weak RNA shape correlation limit must be finite and in (0,1]')
    result=peak_ownership(t,y,ft,fy,apex,start,end,limit)
    if result['rna_peak_shape_pass']:
        result['rna_peak_shape_reason']='weak-support rescue: native background/core checks pass with unshifted shape correlation >= %.3f'%limit
    return result
