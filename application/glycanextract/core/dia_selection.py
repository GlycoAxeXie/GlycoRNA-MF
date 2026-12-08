"""Shared DIA nearest-then-forward selection, locked to one isolation window."""
DIAGNOSTIC_RELATIVE_FRACTION=.001


def window_key(scan):
    if scan.isolation_lower is None or scan.isolation_upper is None:return None
    return (float(scan.isolation_lower),float(scan.isolation_upper))


def dia_forward_scans(scans,rt,mz,seconds=10.):
    limit=float(seconds)/60.
    pool=scans.for_feature(float(rt),float(mz),'DIA',limit,0.) if hasattr(scans,'for_feature') else scans
    eligible=[s for s in pool if window_key(s) is not None and s.isolation_lower<=mz<=s.isolation_upper and abs(float(s.rt)-rt)<=limit+1e-12]
    if not eligible:return []
    seed=min(eligible,key=lambda s:(abs(float(s.rt)-rt),float(s.rt),s.native_id))
    key=window_key(seed)
    following=sorted((s for s in eligible if window_key(s)==key and s.rt>seed.rt),key=lambda s:(s.rt,s.native_id))
    return [seed]+[s for s in following if s is not seed]


def select_dia_scan(scans,rt,mz,seconds,has_diagnostic):
    chain=dia_forward_scans(scans,rt,mz,seconds)
    if not chain:return None
    # With no diagnostic anywhere in the permitted chain, retain the nearest
    # scan as a matched MS2 with zero diagnostic evidence (RNA candidate rule).
    return next((s for s in chain if has_diagnostic(s)),chain[0])
