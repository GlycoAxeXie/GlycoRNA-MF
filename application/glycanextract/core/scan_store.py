"""Decode all spectra in a single streaming pass, reused throughout one job."""
from pathlib import Path
import xml.etree.ElementTree as ET
import os,tempfile,pickle,hashlib
_MEMORY={}
_CONTENT={}
def identity(path):
 p=Path(path).resolve();s=p.stat();key=(str(p),s.st_size,s.st_mtime_ns,s.st_ctime_ns,s.st_ino)
 known=_CONTENT.get(str(p))
 return key+(known[1],) if known is not None and known[0]==key else key
def register_identity(path,sha256):
 p=Path(path).resolve();s=p.stat();key=(str(p),s.st_size,s.st_mtime_ns,s.st_ctime_ns,s.st_ino)
 _CONTENT[str(p)]=(key,sha256)
def cached(path):return _MEMORY.get(identity(path))
def prime(path,cache_dir=None):
 key=identity(path)
 if key in _MEMORY:return _MEMORY[key]
 target=None
 if cache_dir:
  folder=Path(cache_dir);folder.mkdir(parents=True,exist_ok=True)
  target=folder/(hashlib.sha256(repr(key).encode()).hexdigest()+'.scans')
  if target.exists():
   with target.open('rb') as f:stored=pickle.load(f)
   if stored['identity']==key:_MEMORY.clear();_MEMORY[key]=stored;return stored
 from .mzml import _cv,_decode_array
 from .ms2 import _parse_ms2_element
 ms1=[];ms1_ids=[];ms2=[]
 for _,elem in ET.iterparse(str(path),events=('end',)):
  if not elem.tag.endswith('spectrum'):continue
  cv=_cv(elem,'MS:1000511');level=float(cv.attrib.get('value',0)) if cv is not None else 0
  if level==2:
   item=_parse_ms2_element(elem)
   if item is not None:ms2.append(item)
  elif level==1:
   rt=0.;scan=next((x for x in elem.iter() if x.tag.endswith('scan')),None)
   if scan is not None:
    p=_cv(scan,'MS:1000016')
    if p is not None:
     rt=float(p.attrib.get('value','0'))
     if p.attrib.get('unitAccession')=='UO:0000010':rt/=60.
   mz=it=None
   for bda in elem.iter():
    if bda.tag.endswith('binaryDataArray'):
     kind,array=_decode_array(bda)
     if kind=='mz':mz=array
     elif kind=='intensity':it=array
   if mz is not None and it is not None:
    ms1.append((rt,mz,it));ms1_ids.append(elem.attrib.get('id',f'ms1_index={len(ms1)-1}'))
  elem.clear()
 store=dict(identity=key,ms1=ms1,ms1_ids=ms1_ids,ms2=ms2);_MEMORY.clear();_MEMORY[key]=store
 if target:
  fd,tmp=tempfile.mkstemp(dir=target.parent,suffix='.partial')
  try:
   with os.fdopen(fd,'wb') as f:pickle.dump(store,f,protocol=5)
   os.replace(tmp,target)
  finally:
   if os.path.exists(tmp):os.unlink(tmp)
 return store
