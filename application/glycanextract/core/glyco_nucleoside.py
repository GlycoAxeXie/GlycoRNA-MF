"""Opt-in glyco-nucleoside confirmation using the existing MS1/MS2 resources.

This module does not modify the Glycan or RNA modes, their signatures, their
fragment matcher, or any score/integration formula. Every positive dual call
is supported by one selected MS2 scan, never a union of separate scans.
"""
from __future__ import annotations
import csv
import math
import re
from pathlib import Path

import numpy as np

HEADERS = ('Glyco-nucleoside Name', 'Neutral Mass', 'Formula',
           'RNA Signature', 'Glycan Signature')
_TOKEN = re.compile(r'^(?:(?P<name>[^\[\]:=]+?)\s*(?:[:=]|\[)\s*)?'
                    r'(?P<mass>\d+(?:\.\d+)?)\s*\]?$')


def _signature(text):
    """Parse semicolon-separated m/z or `name [m/z]` targets; blanks use defaults."""
    found=[]
    for value in re.split(r'[;,]', str(text or '')):
        value=value.strip()
        if not value:continue
        matched=_TOKEN.fullmatch(value)
        if not matched:raise ValueError(f'Invalid signature {value!r}; use m/z or name [m/z].')
        mass=float(matched['mass'])
        if not math.isfinite(mass) or mass<=0:raise ValueError(f'Invalid signature m/z: {value}')
        found.append((matched['name'].strip() if matched['name'] else f'm/z {mass:.6f}',mass))
    if len({round(x[1],6) for x in found})!=len(found):
        raise ValueError('Repeated signature m/z in one row.')
    return tuple(found)


def load_library(path):
    rows=[];names=set()
    with Path(path).open(encoding='utf-8-sig',newline='') as handle:
        reader=csv.DictReader(handle)
        if tuple(reader.fieldnames or ())!=HEADERS:
            raise ValueError('Glyco-nucleoside Input requires exactly five columns, in order: '+', '.join(HEADERS))
        for line,row in enumerate(reader,2):
            name=(row['Glyco-nucleoside Name'] or '').strip()
            formula=(row['Formula'] or '').strip()
            mass_text=(row['Neutral Mass'] or '').strip()
            if not name or not formula or not mass_text:
                raise ValueError(f'Line {line}: name, neutral mass, and formula are required.')
            try:mass=float(mass_text)
            except ValueError:raise ValueError(f'Line {line}: invalid neutral mass.') from None
            if not math.isfinite(mass) or mass<=0:
                raise ValueError(f'Line {line}: neutral mass must be positive and finite.')
            if not re.fullmatch(r'(?:[A-Z][a-z]?\d*)+',formula):
                raise ValueError(f'Line {line}: invalid molecular formula.')
            if name in names:raise ValueError(f'Line {line}: duplicate name {name}.')
            names.add(name)
            rows.append(dict(name=name,mass=mass,formula=formula,
                             rna=_signature(row['RNA Signature']),
                             glycan=_signature(row['Glycan Signature'])))
    if not rows:raise ValueError('The Glyco-nucleoside Input has no entries.')
    return rows


def ms1_library(rows,path):
    """Adapt five inputs to the existing Glycan MS1 library reader, once per job."""
    with Path(path).open('w',encoding='utf-8-sig',newline='') as handle:
        writer=csv.writer(handle)
        writer.writerow(['Glycan Code','Glycan Composition','Glycan Subtype','Glycan Formula','Neutral Mass'])
        for row in rows:writer.writerow([row['name'],row['name'],'Glyco-nucleoside',row['formula'],row['mass']])
    return path


def _targets(entry,rna_defaults,glycan_defaults):
    return (entry['rna'] or rna_defaults,entry['glycan'] or glycan_defaults)


def default_signatures(rna_library_path=None):
    """Reference live sources, without copying their masses or selection logic."""
    from .resources import default_rna_library
    from .rna_mode import load_rna_product_library
    from .diagnostic_filter import APPROVED
    products=load_rna_product_library(rna_library_path or default_rna_library())
    rna=tuple((f'RNA {code}',float(data['product_mz'])) for code,data in products.items())
    glycan=tuple((name,float(mz)) for values in APPROVED.values() for mz,name in values)
    return rna,glycan


def scan_hits(scan,targets,ppm):
    """Actual diagnostic centroids, with no duplicate use inside a family."""
    from .glyconuc_attribution import diagnostic_hits
    return diagnostic_hits(scan,targets,float(ppm))


def _weighted_ppm(hits):
    """Intensity-weighted mass error for one diagnostic-ion family on one scan."""
    if not hits:
        return None
    weights=np.asarray([max(float(x['intensity']),0.0) for x in hits],dtype=float)
    errors=np.asarray([(float(x['observed_mz'])-float(x['theoretical_mz']))/
                       float(x['theoretical_mz'])*1e6 for x in hits],dtype=float)
    total=float(weights.sum())
    return float(np.dot(weights,errors)/total) if total>0 else None


def selected_scan(scans,rt,mz,charge,method,targets):
    """Compatibility selector only; final confirmation requires full ownership."""
    from .glyconuc_attribution import local_selector
    return local_selector(scans,rt,mz,charge,method,targets)


def annotate(df,scans,rows,method,rna_library_path=None,display_cache=None,ms1=None,ms1_ids=None):
    from .glyconuc_attribution import assign_features
    return assign_features(df,scans,rows,method,rna_library_path,display_cache,ms1,ms1_ids)


def confirmed(df):
    from .glyconuc_attribution import confirmation_mask
    return df.loc[confirmation_mask(df)].copy()
