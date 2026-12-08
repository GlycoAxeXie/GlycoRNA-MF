"""Vendor-aware, metadata-grounded mzML input helpers.
Vendor selection is metadata validation, never an unverified mass/intensity correction.
"""
from pathlib import Path
import xml.etree.ElementTree as ET
import numpy as np
from .mzml import iter_ms1

VENDOR_MARKERS={'Agilent': ('agilent',),'SCIEX':('sciex','ab sciex','applied biosystems','qtrap','tripletof'), 'Thermo':('thermo','orbitrap','ltq'), 'Waters':('waters','synapt','xevo'), 'Bruker':('bruker','tims'), 'Shimadzu':('shimadzu',)}

def detect_vendor_from_mzml(path):
    from .input_formats import validate_mzml_path
    path=validate_mzml_path(path)
    chunks=[]
    with open(path,'rb') as f:
        chunks.append(f.read(300000).decode('utf-8','ignore').lower())
    header=' '.join(chunks)
    found=[v for v,aliases in VENDOR_MARKERS.items() if any(a in header for a in aliases)]
    return found[0] if len(found)==1 else 'Unknown'

def nearest_ms1_spectrum(path,rt,target_mz,half_width=5):
    """Return the actual nearest MS1 scan in a +/-half_width m/z display range."""
    best=None;gap=float('inf')
    for scan_rt,mz,intensity in iter_ms1(path):
        d=abs(float(scan_rt)-float(rt))
        if d<gap:
            left=np.searchsorted(mz,target_mz-half_width);right=np.searchsorted(mz,target_mz+half_width,side='right')
            best=(float(scan_rt),np.asarray(mz[left:right]).copy(),np.asarray(intensity[left:right]).copy());gap=d
        elif scan_rt>rt and d>gap: break
    return best
