"""Composition-aware near-isobar diagnostics; no sample or reference data."""
from __future__ import annotations
import numpy as np
PROTON=1.007276466621
C13=1.00335483507
# Residue mass difference 2*C6H10O4 - C11H17NO8 = C H3 - N.
TWO_FUC_MINUS_NEUAC=1.020401 # same precision as the supplied mass database
ISOTOPE_RESIDUAL=TWO_FUC_MINUS_NEUAC-C13

def composition_counts(name):
 """Unambiguous library compositions, including single-digit compact codes."""
 try:
  if isinstance(name,(tuple,list)):
   result=tuple(map(int,name));return result if len(result)==4 and min(result)>=0 else None
  value=str(name).strip()
  import re
  match=re.fullmatch(r'H(\d+)N(\d+)F(\d+)A(\d+)',value,re.IGNORECASE)
  if match:return tuple(map(int,match.groups()))
  parts=value.split('_') if '_' in value else list(value) if value.isdigit() and len(value)==4 else []
  result=tuple(map(int,parts))
  return result if len(result)==4 and min(result)>=0 else None
 except (ValueError,TypeError):return None

def library_compositions(path):
 """Use explicit composition metadata, including counts greater than nine."""
 import csv
 result={}
 with open(path,encoding='utf-8-sig',newline='') as stream:
  reader=csv.DictReader(stream)
  fields={''.join(c for c in key.lower() if c.isalnum()):key for key in reader.fieldnames or []}
  code=next((fields[k] for k in ('glycancode','code','name','glycanname') if k in fields),None)
  composition=next((fields[k] for k in ('glycancomposition','composition') if k in fields),None)
  if not code or not composition:return result
  for row in reader:
   key=str(row.get(code,'')).strip().replace('_','');value=composition_counts(row.get(composition,''))
   if value is not None:result[key]=value if key not in result or result[key]==value else None
 return result

def replacement_steps(higher,lower):
 """n substitutions of one NeuAc by two Fuc, independent of code/color/RT."""
 x=composition_counts(higher);y=composition_counts(lower)
 if x is None or y is None or x[:2]!=y[:2]:return 0
 n=y[3]-x[3]
 return n if n>0 and x[2]-y[2]==2*n else 0

def composition_relation(a,b):
 try:x=tuple(map(int,a.split('_')));y=tuple(map(int,b.split('_')))
 except (ValueError,AttributeError):return None
 if len(x)!=4 or len(y)!=4 or x[:2]!=y[:2]:return None
 df=x[2]-y[2];ds=x[3]-y[3]
 if (df,ds)==(2,-1):return dict(higher=a,lower=b,neutral_delta=TWO_FUC_MINUS_NEUAC)
 if (df,ds)==(-2,1):return dict(higher=b,lower=a,neutral_delta=TWO_FUC_MINUS_NEUAC)
 return None

def alias_pair(higher,lower,rt_tolerance=.15,ppm=10.):
 """Flag a possible M+1 alias, without merging distinct compositions.

 Independent monoisotopic/envelope evidence retains the composition.  This
 predicate alone never changes a Volume: shared-centroid confirmation and co-elution remain audit evidence.
 Primary charge families are retained; competitive associated charges use
 the restored v0.55 reservation policy.
 """
 r=composition_relation(higher['library_name'],lower['library_name'])
 if r is None or r['higher']!=higher['library_name']:return False
 if abs(higher['rt']-lower['rt'])>rt_tolerance:return False
 for f in (higher,lower):
  z=int(f['charge']);expected=float(f['theoretical_mz']);actual=float(f['observed_mz'])
  if z not in (1,2,3) or abs(1e6*(actual/expected-1))>ppm:return False
 if not (higher.get('pre_isotope_ratio',0)>.5 and higher.get('pre_isotope_corr',0)>.9):return False
 if lower.get('isotope_cosine',0)-higher.get('isotope_cosine',0)<.02:return False
 if lower.get('isotope_corr_m1',0)<.9:return False
 mass_lower=int(lower['charge'])*(lower['observed_mz']-PROTON)
 z=int(higher['charge']);as_isotope=(mass_lower+C13)/z+PROTON
 return abs(higher['observed_mz']-as_isotope)<=.0025+as_isotope*7e-6
