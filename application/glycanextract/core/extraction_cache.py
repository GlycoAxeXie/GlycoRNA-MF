"""Bounded exact extraction outputs, independent of ownership allocation."""
from collections import OrderedDict
import weakref
_CACHE=OrderedDict();_BYTES=0;_LIMIT=256*1024*1024
HITS=0;MISSES=0
def extract(mz,intensity,targets,parameters,compute):
 global _BYTES,HITS,MISSES
 key=(id(mz),id(intensity),targets.tobytes(),parameters);entry=_CACHE.get(key)
 if entry is not None and entry[0]() is mz and entry[1]() is intensity:HITS+=1;_CACHE.move_to_end(key);return entry[2]
 MISSES+=1;result=compute();arrays=result if isinstance(result,tuple) else (result,);size=sum(a.nbytes for a in arrays)+len(key[2])+192
 if size<=_LIMIT:
  if entry is not None:_BYTES-=entry[3];del _CACHE[key]
  while _CACHE and _BYTES+size>_LIMIT:
   _,old=_CACHE.popitem(last=False);_BYTES-=old[3]
  for a in arrays:a.flags.writeable=False
  _CACHE[key]=(weakref.ref(mz),weakref.ref(intensity),result,size);_BYTES+=size
 return result
def stats():return dict(hits=HITS,misses=MISSES,bytes=_BYTES,limit=_LIMIT)
