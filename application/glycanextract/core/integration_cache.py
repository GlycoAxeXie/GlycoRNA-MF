"""Exact native integration input cache. Original integrators stay unchanged."""
from collections import OrderedDict
import functools,hashlib,pickle,zlib
import numpy as np
_CACHE=OrderedDict();_BYTES=0;_LIMIT=128*1024*1024
HITS=0;MISSES=0
def freeze(v):
 if isinstance(v,np.ndarray):return ('array',v.dtype.str,v.shape,v.tobytes(order='C'))
 if isinstance(v,(tuple,list)):return tuple(freeze(x) for x in v)
 if isinstance(v,dict):return tuple(sorted((k,freeze(x)) for k,x in v.items()))
 return v
def wrap(native):
 if getattr(native,'_exact_cache',False):return native
 @functools.wraps(native)
 def cached(f,t,A,targets,*args,**kwargs):
  global HITS,MISSES,_BYTES
  payload=pickle.dumps((float(f['rt']),int(f['charge']),f.get('library_name'),freeze(np.asarray(t)),freeze(np.asarray(A)),freeze(np.asarray(targets)),freeze(args),freeze(kwargs)),protocol=5)
  key=(native,hashlib.blake2b(payload,digest_size=16).digest());entry=_CACHE.get(key)
  if entry is not None and zlib.decompress(entry[0])==payload:
   HITS+=1;_CACHE.move_to_end(key);return pickle.loads(zlib.decompress(entry[1]))
  MISSES+=1;result=native(f,t,A,targets,*args,**kwargs)
  encoded=zlib.compress(payload,1);answer=zlib.compress(pickle.dumps(result,protocol=5),1);size=len(encoded)+len(answer)+256
  if size<=_LIMIT:
   if entry is not None:_BYTES-=entry[2];del _CACHE[key]
   while _CACHE and _BYTES+size>_LIMIT:
    _,old=_CACHE.popitem(last=False);_BYTES-=old[2]
   _CACHE[key]=(encoded,answer,size);_BYTES+=size
  return result.copy()
 cached._exact_cache=True;return cached
def install():
 from . import quantitation as q,retained_quantitation as rq
 q.integrate_feature=wrap(q.integrate_feature);rq.integrate_feature=wrap(rq.integrate_feature);rq.integrate_precision=wrap(rq.integrate_precision)
def stats():return dict(hits=HITS,misses=MISSES,bytes=_BYTES,limit=_LIMIT)
