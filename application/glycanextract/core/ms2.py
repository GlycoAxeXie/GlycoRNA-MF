"""Independent MS/MS evidence layer; never changes validated v0.89 MS1 quantitation.

DDA: precursor target comparison and scans within +/- 1 min of feature apex.
DIA: require precursor mass inside the actual isolation window and +/- 10 s; search forward from the nearest scan in the same isolation window.
The oxonium ions are compositional evidence, not structure-specific proof.
"""
from __future__ import annotations
from dataclasses import dataclass
import xml.etree.ElementTree as ET
import numpy as np
from .mzml import _cv, _decode_array

# Theoretical positive-mode glycan diagnostic product ions (m/z).
GLYCAN_IONS = {
    'HexNAc 138': 138.05495,
    'HexNAc 144': 144.06552,
    'HexNAc-2H2O': 168.06552,
    'Hex': 163.06010,
    'HexNAc-H2O': 186.07608,
    'HexNAc 204': 204.08665,
    'Hex-HexNAc': 366.13947,
    'NeuAc-H2O': 274.09213,
    'NeuAc': 292.10269,
    'Hex2-HexNAc': 528.19230,
    'Fuc-HexNAc': 350.14456,
    'HexNAc2': 407.16600,
    'NeuGc': 308.09761,
    'NeuGc-H2O': 290.08705,
    'Hex-HexNAc-NeuAc': 657.23489,
}

@dataclass
class MS2Scan:
    rt: float
    native_id: str
    precursor_mz: float | None
    selected_charge: int | None
    isolation_lower: float | None
    isolation_upper: float | None
    mz: np.ndarray
    intensity: np.ndarray
    is_profile: bool = False


def _value(scope, accession):
    p=_cv(scope,accession)
    if p is None or 'value' not in p.attrib: return None
    try: return float(p.attrib['value'])
    except (ValueError,TypeError): return None


def read_ms2(path, max_spectra=None):
    """Streaming reader supports uncompressed/zlib binary arrays, 32/64 bit.

    Isolation window is returned in measured m/z; absent isolation metadata is
    not invented and DIA cannot be matched without a declared isolation window.
    """
    from .scan_store import cached
    stored=cached(path)
    if stored is not None and max_spectra is None:return stored['ms2']
    out=[]
    for _,elem in ET.iterparse(str(path),events=('end',)):
        if not elem.tag.endswith('spectrum'): continue
        level=_value(elem,'MS:1000511')
        if level!=2:
            elem.clear();continue
        scan=next((x for x in elem.iter() if x.tag.endswith('scan')),None)
        rtparam=_cv(scan,'MS:1000016') if scan is not None else None
        rt=float(rtparam.attrib.get('value',0)) if rtparam is not None else 0.
        if rtparam is not None and rtparam.attrib.get('unitAccession')=='UO:0000010': rt/=60.
        pre=next((x for x in elem.iter() if x.tag.endswith('precursor')),None)
        selected=None; charge=None; low=None; high=None
        if pre is not None:
            ions=next((x for x in pre.iter() if x.tag.endswith('selectedIon')),None)
            if ions is not None:
                selected=_value(ions,'MS:1000744')
                zz=_value(ions,'MS:1000041')
                charge=int(zz) if zz is not None else None
            iso=next((x for x in pre.iter() if x.tag.endswith('isolationWindow')),None)
            if iso is not None:
                center=_value(iso,'MS:1000827')
                lower=_value(iso,'MS:1000828')
                upper=_value(iso,'MS:1000829')
                if center is not None and lower is not None and upper is not None:
                    low=center-lower; high=center+upper
        mz=intensity=None
        for bda in elem.iter():
            if bda.tag.endswith('binaryDataArray'):
                k,a=_decode_array(bda)
                if k=='mz': mz=a
                if k=='intensity': intensity=a
        if mz is not None and intensity is not None:
            out.append(MS2Scan(rt,elem.attrib.get('id',''),selected,charge,low,high,mz,intensity, _cv(elem,'MS:1000128') is not None))
        elem.clear()
        if max_spectra is not None and len(out)>=max_spectra: break
    return out


def glycan_fragments(scan, ppm=20., min_relative_intensity=0.001):
    """Locate oxonium/product ions on a centroided MS2 spectrum."""
    from .dia_selection import DIAGNOSTIC_RELATIVE_FRACTION
    min_relative_intensity=DIAGNOSTIC_RELATIVE_FRACTION
    if len(scan.mz)==0:return []
    key=(float(ppm),float(min_relative_intensity))
    cache=getattr(scan,'_diagnostic_cache',{})
    if key in cache:return cache[key]
    maximum=float(np.max(scan.intensity))
    if maximum<=0:return []
    found=[]
    for name,target in GLYCAN_IONS.items():
        cand=np.where((np.abs(scan.mz-target)<=target*ppm*1e-6)&(scan.intensity>maximum*min_relative_intensity))[0]
        if len(cand):
            idx=int(cand[np.argmax(scan.intensity[cand])])
            found.append(dict(name=name,theoretical_mz=target,observed_mz=float(scan.mz[idx]),intensity=float(scan.intensity[idx]),relative_intensity=float(scan.intensity[idx])/maximum))
    cache[key]=found;scan._diagnostic_cache=cache
    return found


def match_feature(scans,rt,precursor_mz,mode='DDA',dda_minutes=1.,dia_seconds=10.,precursor_ppm=20.,fragment_ppm=20.,min_relative_intensity=0.001,return_all=False):
    """Match by actual selected precursor (DDA) or measured isolation window (DIA).

    In DDA a scan with no selected precursor is not treated as a positive match.
    In DIA a scan with no isolation boundary is not treated as a positive match.
    """
    if str(mode).upper()=='DIA':
        from .dia_selection import select_dia_scan
        from .diagnostic_filter import count_selected_fragments
        selected=select_dia_scan(scans,float(rt),float(precursor_mz),dia_seconds,
            lambda s:count_selected_fragments(glycan_fragments(s,fragment_ppm,.001))>0)
        if selected is None:return []
        return [dict(scan=selected,rt_delta_seconds=abs(selected.rt-float(rt))*60,
                     precursor_mass_error_ppm=None,fragments=glycan_fragments(selected,fragment_ppm,.001))]
    mode=mode.upper()
    if mode not in ('DDA','DIA'): raise ValueError('mode must be DDA or DIA')
    time_limit=dda_minutes if mode=='DDA' else dia_seconds/60.
    candidates=[]
    pool=scans.for_feature(float(rt),float(precursor_mz),mode,time_limit,precursor_ppm) if hasattr(scans,'for_feature') else scans
    for s in pool:
        gap=abs(s.rt-float(rt))
        if gap>time_limit:continue
        if mode=='DDA':
            if s.precursor_mz is None:continue
            mass_error=(s.precursor_mz-precursor_mz)/precursor_mz*1e6
            matched=abs(mass_error)<=precursor_ppm
        else:
            if s.isolation_lower is None or s.isolation_upper is None:continue
            matched=s.isolation_lower<=precursor_mz<=s.isolation_upper
            mass_error=None
        if not matched:continue
        ions=glycan_fragments(s,fragment_ppm,min_relative_intensity)
        candidates.append(dict(scan=s,rt_delta_seconds=gap*60,precursor_mass_error_ppm=mass_error,fragments=ions))
    # DDA: select the precursor-matched MS2 closest to the feature apex RT.
    # Diagnostic ions are evaluated only AFTER choosing that scan; do not
    # prioritize a more distant, fragment-rich scan. DIA is handled above by its locked-window forward selector.
    candidates.sort(key=lambda x:(x['rt_delta_seconds'], abs(x['precursor_mass_error_ppm']) if x['precursor_mass_error_ppm'] is not None else 0.0, x['scan'].native_id))
    return candidates[:1] if mode=='DIA' and not return_all else candidates


def _parse_ms2_element(elem):
    scan=next((x for x in elem.iter() if x.tag.endswith('scan')),None)
    rtparam=_cv(scan,'MS:1000016') if scan is not None else None
    rt=float(rtparam.attrib.get('value',0)) if rtparam is not None else 0.
    if rtparam is not None and rtparam.attrib.get('unitAccession')=='UO:0000010': rt/=60.
    pre=next((x for x in elem.iter() if x.tag.endswith('precursor')),None)
    selected=None; charge=None; low=None; high=None
    if pre is not None:
        ions=next((x for x in pre.iter() if x.tag.endswith('selectedIon')),None)
        if ions is not None:
            selected=_value(ions,'MS:1000744')
            zz=_value(ions,'MS:1000041')
            charge=int(zz) if zz is not None else None
        iso=next((x for x in pre.iter() if x.tag.endswith('isolationWindow')),None)
        if iso is not None:
            center=_value(iso,'MS:1000827')
            lower=_value(iso,'MS:1000828')
            upper=_value(iso,'MS:1000829')
            if center is not None and lower is not None and upper is not None:
                low=center-lower; high=center+upper
    mz=intensity=None
    for bda in elem.iter():
        if bda.tag.endswith('binaryDataArray'):
            k,a=_decode_array(bda)
            if k=='mz': mz=a
            if k=='intensity': intensity=a
    if mz is not None and intensity is not None:
        return MS2Scan(rt,elem.attrib.get('id',''),selected,charge,low,high,mz,intensity, _cv(elem,'MS:1000128') is not None)
    return None
