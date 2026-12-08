"""Reuse identical centroid queries within one unchanged scan only."""
from contextlib import contextmanager
HITS=0;MISSES=0
@contextmanager
def scan_cache(mz,intensity):
 from . import near_mass_ownership as own
 native=own._indices;memo={}
 def indices(source,signal,target,ppm,mode,tracked=False,spacing_mz=.0015,spacing_ppm=15.,observed=None):
  global HITS,MISSES
  if source is not mz or signal is not intensity:return native(source,signal,target,ppm,mode,tracked,spacing_mz,spacing_ppm,observed)
  key=(float(target),float(ppm),mode,bool(tracked),float(spacing_mz),float(spacing_ppm),None if observed is None else float(observed))
  if key in memo:HITS+=1;return memo[key]
  MISSES+=1;result=native(source,signal,target,ppm,mode,tracked,spacing_mz,spacing_ppm,observed);memo[key]=result;return result
 own._indices=indices
 try:yield
 finally:own._indices=native
def stats():return dict(hits=HITS,misses=MISSES)
