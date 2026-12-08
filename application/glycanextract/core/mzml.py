"""Minimal streaming mzML MS1 reader used by GlycanExtract.
Reads centroid m/z/intensity arrays without using MS2 information.
"""
from __future__ import annotations
import base64, zlib
import xml.etree.ElementTree as ET
import numpy as np


def _cv(elem, accession):
    for x in elem.iter():
        if x.tag.endswith('cvParam') and x.attrib.get('accession') == accession:
            return x
    return None


def _decode_array(bda):
    kind = None
    if _cv(bda, 'MS:1000514') is not None: kind = 'mz'
    if _cv(bda, 'MS:1000515') is not None: kind = 'intensity'
    if kind is None: return None, None
    is64 = _cv(bda, 'MS:1000523') is not None
    compressed = _cv(bda, 'MS:1000574') is not None
    binary = next((x for x in bda if x.tag.endswith('binary')), None)
    if binary is None or not binary.text: return kind, np.empty(0)
    raw = base64.b64decode(binary.text)
    if compressed: raw = zlib.decompress(raw)
    return kind, np.frombuffer(raw, dtype='<f8' if is64 else '<f4').astype(float, copy=False)


def iter_ms1(path):
    """Yield (rt_minutes, mz_array, intensity_array) for MS1 only."""
    from .scan_store import cached
    stored=cached(path)
    if stored is not None:
        yield from stored['ms1'];return
    for event, elem in ET.iterparse(path, events=('end',)):
        if not elem.tag.endswith('spectrum'): continue
        ms = _cv(elem, 'MS:1000511')
        if ms is None or int(float(ms.attrib.get('value','0'))) != 1:
            elem.clear(); continue
        rt = 0.0
        scan = next((x for x in elem.iter() if x.tag.endswith('scan')), None)
        if scan is not None:
            p = _cv(scan, 'MS:1000016')
            if p is not None:
                rt = float(p.attrib.get('value','0'))
                # UO:0000010 = second
                if p.attrib.get('unitAccession') == 'UO:0000010': rt /= 60.0
        mz = inten = None
        for bda in elem.iter():
            if bda.tag.endswith('binaryDataArray'):
                k,a = _decode_array(bda)
                if k == 'mz': mz=a
                elif k == 'intensity': inten=a
        if mz is not None and inten is not None: yield rt, mz, inten
        elem.clear()
