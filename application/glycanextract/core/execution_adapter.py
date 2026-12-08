"""Execution-only array storage for original v1.05 quantification functions.

Keep the package bytes unchanged. Replace only the trace collection loop and
skip competitors already excluded by the original +/-0.15 min condition.
Original integrators, feature boundaries, scores and normalization still run.
"""
import ast,inspect,bisect,time,functools,tempfile,os,weakref
import numpy as np
from glycanextract.core.mzml import iter_ms1
from glycanextract.core.extraction import extract_tracked_intensities
_cache={}
_neighbor_cache={}
_precision_mask=None
_allocation_reuse={}
_INSTALLED=None

def reset_allocation_reuse():
 _allocation_reuse.clear()

def _remove_mapping(mapping,path):
 try:
  mapping.close()
  os.unlink(path)
 except (OSError,BufferError):pass

def _mapped_array(shape,fill):
 fd,path=tempfile.mkstemp(prefix='v105_traces_',suffix='.bin',dir=os.environ.get('GE_TRACE_DIR'));os.close(fd)
 a=np.memmap(path,dtype=np.float64,mode='w+',shape=shape);a[:]=fill
 weakref.finalize(a,_remove_mapping,a._mmap,path)
 return a

def allocate(shape,fill):
 if np.prod(shape)*8 < 1_000_000_000:
  return np.full(shape,fill,dtype=np.float64)
 return _mapped_array(shape,fill)

def set_precision_mask(mask):
 global _precision_mask
 _precision_mask=list(mask)

def exact_batch(mz,it,xs,ppm,mode):
 tol=xs*ppm*1e-6
 lo=np.searchsorted(mz,np.nextafter(xs-tol,-np.inf),'left')
 hi=np.searchsorted(mz,np.nextafter(xs+tol,np.inf),'right')
 counts=hi-lo;out=np.zeros(len(xs),dtype=float);single=counts==1
 out[single]=np.asarray(it[lo[single]],dtype=float)
 for k in np.flatnonzero(counts>1):
  seg=np.asarray(it[lo[k]:hi[k]],float)
  out[k]=float(np.sum(seg)) if mode=='centroid_sum' else float(np.max(seg))
 return out

def collect(feats,path,target_func,maxiso,charges,ppm,mode,rt_min,rt_max,mz_min,mz_max,margin,precision,spacing_mz,spacing_ppm):
 from .scan_store import identity
 key=(identity(path),rt_min,rt_max,mz_min,mz_max)
 if key not in _cache:
  scans=[]
  for rt,mz,it in iter_ms1(path):
   if rt_min is not None and rt<rt_min:continue
   if rt_max is not None and rt>rt_max:continue
   a=0 if mz_min is None else np.searchsorted(mz,mz_min);b=len(mz) if mz_max is None else np.searchsorted(mz,mz_max,'right')
   scans.append((rt,mz[a:b],it[a:b]))
  _cache[key]=scans
 scans=_cache[key];times=np.asarray([x[0] for x in scans]);state=[];matrix=[];first=[];last=[];lengths=[]
 for fi,f in enumerate(feats):
  center=float(f['rt']);lo=float(f.get('peak_start_rt',center-.5));hi=float(f.get('peak_end_rt',center+.5));winlo=min(lo,center)-margin;winhi=max(hi,center)+margin
  tg=target_func(f,maxiso,charges=charges);vtg=target_func(f,maxiso,measured=True,charges=charges)
  a=int(np.searchsorted(times,winlo,'left'));b=int(np.searchsorted(times,winhi,'right'))
  if precision and _precision_mask is not None and not _precision_mask[fi]:a=b=0
  if f.get('glycan_quant_role')=='charge_member':a=b=0
  state.append({'targets':tg,'volume_targets':vtg,'rt':times[a:b],'lo':winlo,'hi':winhi});matrix.append([x for _,_,x in tg+vtg]);first.append(a);last.append(b);lengths.append(b-a)
 width=len(matrix[0]) if matrix else 0;nch=width//2
 offsets=np.r_[0,np.cumsum(lengths)];storage=allocate((int(offsets[-1]),width),0.)
 observed=allocate((int(offsets[-1]),nch),np.nan) if precision else None
 first=np.asarray(first);last=np.asarray(last);matrix=np.asarray(matrix)
 from . import near_mass_ownership as own
 reuse_key=(identity(path),rt_min,rt_max,mz_min,mz_max,margin,bool(precision),tuple(charges),maxiso,ppm,mode,spacing_mz,spacing_ppm)
 old=_allocation_reuse.get(reuse_key)
 plans_now=tuple(f.get('near_mass_exclude_ions','[]') for f in feats)
 banned_now=tuple(frozenset(f.get('_ownership_banned',())) for f in feats)
 valid_reuse=(old is not None and any(p!='[]' for p in plans_now)
              and old['plans']==plans_now and len(old['bans'])==len(banned_now)
              and np.array_equal(old['first'],first) and np.array_equal(old['last'],last)
              and np.array_equal(old['matrix'],matrix)
              and all(previous<=current for previous,current in zip(old['bans'],banned_now)))
 changed_times={t for previous,current in zip(old['bans'],banned_now) for t,z,k in current-previous} if valid_reuse else set()
 if valid_reuse:
  for j,s in enumerate(old['state']):
   storage[offsets[j]:offsets[j+1],:nch]=s['ys'].T
   storage[offsets[j]:offsets[j+1],nch:]=s['vys'].T
   if precision:observed[offsets[j]:offsets[j+1]]=s['vobs'].T
  own._RECEIPTS.update(x for x in old['receipts'] if x[1] not in changed_times)
  for feature_key,points in old['withheld'].items():
   own._WITHHELD.setdefault(feature_key,set()).update(x for x in points if x[0] not in changed_times)
  print(f'TRACE_REUSE unchanged_scans={sum(float(t) not in changed_times for t in times)} changed_scans={len(changed_times)}',flush=True)
 from .near_mass_ownership import context as ownership_context
 ownership=ownership_context(feats,precision,charges,spacing_mz,spacing_ppm)
 from .scan_store import cached as cached_scans
 stored=cached_scans(path)
 source_ids=[sid for sid,(scan_rt,_,_) in zip(stored.get('ms1_ids',()),stored['ms1'])
             if (rt_min is None or scan_rt>=rt_min) and (rt_max is None or scan_rt<=rt_max)] if stored else []
 # Maintain the same feature-index-ordered active window as the original
 # (first <= scan_index < last), without testing every feature on every scan.
 # Zero-length windows must never enter the active set.
 from bisect import bisect_left, insort
 starts=[[] for _ in scans];ends=[[] for _ in range(len(scans)+1)]
 for j,(a,b) in enumerate(zip(first,last)):
  if a<b:
   starts[int(a)].append(j)
   ends[int(b)].append(j)
 active=[];ids=np.empty(0,dtype=np.intp);unique=np.empty(0);inverse=np.empty(0,dtype=np.intp)
 for i,(rt,mz,it) in enumerate(scans):
  changed=bool(ends[i] or starts[i])
  for j in ends[i]:
   pos=bisect_left(active,j)
   if pos>=len(active) or active[pos]!=j:raise AssertionError('Active feature window mismatch')
   active.pop(pos)
  for j in starts[i]:insort(active,j)
  if changed:
   ids=np.asarray(active,dtype=np.intp)
   if len(ids):
    targets=matrix[ids].reshape(-1)
    unique,inverse=np.unique(targets,return_inverse=True)
  if valid_reuse and float(rt) not in changed_times:continue
  scan_id=source_ids[i] if i<len(source_ids) else i
  if not len(ids):continue
  from .extraction_cache import extract as cached_extract
  vals=cached_extract(mz,it,unique,('window',ppm,mode),lambda:exact_batch(mz,it,unique,ppm,mode))[inverse].reshape(len(ids),width)
  if precision:
   tracked,obs=cached_extract(mz,it,unique,('tracked',spacing_mz,spacing_ppm),lambda:extract_tracked_intensities(mz,it,unique,spacing_mz,spacing_ppm,return_mz=True))
   vals[:,nch:]=tracked[inverse].reshape(len(ids),width)[:,nch:]
   observed[offsets[ids]+i-first[ids]]=obs[inverse].reshape(len(ids),width)[:,nch:]
  from .near_mass_ownership import reserve
  from .ownership_cache import scan_cache
  with scan_cache(mz,it):
   for row_index,feature_index in enumerate(ids):
    f=feats[int(feature_index)]
    if f.get('near_mass_exclude_ions','[]')!='[]':
     vals[row_index,:nch]=reserve(f,rt,mz,it,state[int(feature_index)]['targets'],vals[row_index,:nch],ppm,mode,ownership_context=ownership,scan_id=scan_id)
     vals[row_index,nch:]=reserve(f,rt,mz,it,state[int(feature_index)]['volume_targets'],vals[row_index,nch:],ppm,mode,observed[offsets[int(feature_index)]+i-first[int(feature_index)]] if precision else None,ownership,scan_id=scan_id)
     if precision:
      oi=offsets[int(feature_index)]+i-first[int(feature_index)]
      observed[oi]=np.where(vals[row_index,nch:]>0,observed[oi],np.nan)
  # Two different neutral masses can put different charge states on the same
  # measured centroid. The neutral-mass near-isobar graph cannot see this.
  # Reserve a shared monoisotope for the independently supported envelope
  # when the other hypothesis has no leading isotope evidence. This operates
  # on the native source centroid, before the unchanged volume integrator.
  sources={}
  for row_index,feature_index in enumerate(ids):
   f=feats[int(feature_index)]
   if f.get('glycan_quant_role')=='charge_member' or not float(f.get('peak_start_rt',f['rt']))<=rt<=float(f.get('peak_end_rt',f['rt'])):continue
   z=int(f['charge']);j=next((j for j,(charge,k,_) in enumerate(state[int(feature_index)]['volume_targets']) if charge==z and k==0),None)
   if j is None or vals[row_index,nch+j]<=0:continue
   target=state[int(feature_index)]['volume_targets'][j][2]
   if precision:
    source=observed[offsets[int(feature_index)]+i-first[int(feature_index)],j]
    source_id=int(np.searchsorted(mz,source)) if np.isfinite(source) else -1
    if source_id>=len(mz) or (source_id>=0 and mz[source_id]!=source):source_id=-1
   else:
    tol=target*ppm*1e-6
    left=int(np.searchsorted(mz,target-tol,'left'));right=int(np.searchsorted(mz,target+tol,'right'))
    valid=np.flatnonzero(it[left:right]>0)
    source_id=left+int(valid[0]) if len(valid)==1 else -1
   if source_id>=0:sources.setdefault(source_id,[]).append((row_index,int(feature_index),j))
  for claims in sources.values():
   if len(claims)<2:continue
   strong=[c for c in claims if float(feats[c[1]].get('isotope_cosine',0))>=.95 and float(feats[c[1]].get('isotope_corr_m1',0))>=.9 and float(feats[c[1]].get('isotope_corr_m2',0))>=.85]
   if len(strong)!=1:continue
   winner=feats[strong[0][1]]
   for row_index,feature_index,j in claims:
    f=feats[feature_index]
    if str(f['code'])==str(winner['code']) or int(f['charge'])==int(winner['charge']):continue
    if float(f.get('isotope_cosine',1))>=.6 or float(f.get('isotope_corr_m1',1))>=.5:continue
    vals[row_index,nch+j]=0.
    if precision:observed[offsets[feature_index]+i-first[feature_index],j]=np.nan
  storage[offsets[ids]+i-first[ids]]=vals
  if i%200==0:print(f'TRACE_COLLECTION scan={i+1}/{len(scans)} active_features={len(ids)}',flush=True)
 for j,s in enumerate(state):
  s['ys']=storage[offsets[j]:offsets[j+1],:nch].T
  s['vys']=storage[offsets[j]:offsets[j+1],nch:].T
  if precision:s['vobs']=observed[offsets[j]:offsets[j+1]].T
  # A feature whose complete scan window is unchanged has byte-identical
  # integration inputs. Reuse its native result in the next ownership round.
  if valid_reuse and 'raw_results' in old and not any(float(t) in changed_times for t in times[first[j]:last[j]]):
   s['_incremental']=(old,j)
 print(f'TRACE_COLLECTION_COMPLETE features={len(feats)} points={int(offsets[-1])} array_MB={storage.nbytes/1e6:.1f}',flush=True)
 if any(p!='[]' for p in plans_now):
  _allocation_reuse[reuse_key]=dict(plans=plans_now,bans=banned_now,first=first,last=last,matrix=matrix,
                                    state=state,receipts=set(own._RECEIPTS),
                                    withheld={k:set(v) for k,v in own._WITHHELD.items()})
  reuse_record=_allocation_reuse[reuse_key]
  for s in state:s['_record']=reuse_record
 return state

def reuse_result(s,results,area_profiles):
 entry=s.get('_incremental')
 if entry is None:return False
 old,j=entry
 results.append(old['raw_results'][j].copy())
 area_profiles.append(old['area_profiles'][j])
 return True

def record_results(state,results,area_profiles):
 if state and '_record' in state[0]:
  record=state[0]['_record']
  record['raw_results']=[r.copy() for r in results]
  record['area_profiles']=list(area_profiles)

def neighbors(features,f):
 # Preserve original iteration order, and its strict floating comparison.
 key=id(features)
 if key not in _neighbor_cache:
  rts=np.asarray([g['rt'] for g in features]);_neighbor_cache[key]=(features,rts,bool(np.all(np.diff(rts)>=0)))
 _,rts,ordered=_neighbor_cache[key]
 if ordered:
  a=np.searchsorted(rts,f['rt']-.150000000001,'left');b=np.searchsorted(rts,f['rt']+.150000000001,'right')
  return features[int(a):int(b)]
 ids=np.flatnonzero(np.abs(rts-f['rt'])<=.150000000001)
 return (features[int(i)] for i in ids)

class Transform(ast.NodeTransformer):
 def visit_For(self,node):
  self.generic_visit(node)
  if isinstance(node.target,ast.Name) and node.target.id=='g' and isinstance(node.iter,ast.Name) and node.iter.id in ('feats','features'):
   node.iter=ast.Call(ast.Name('_execution_neighbors',ast.Load()),[node.iter,ast.Name('f',ast.Load())],[])
  return node

def install():
 global _INSTALLED
 if _INSTALLED is not None:return _INSTALLED
 from .integration_cache import install as install_cache
 install_cache()
 from glycanextract.core import quantitation as q,retained_quantitation as rq
 from glycanextract.core import near_isobar
 near_isobar.composition_relation=functools.lru_cache(maxsize=262144)(near_isobar.composition_relation)
 original={'baseline':q._quantify_baseline,'retained':rq.quantify_features,'quantify':q.quantify_features}
 for module,name,kind in [(q,'_quantify_baseline','baseline'),(rq,'quantify_features','retained'),(q,'_quantify_features_native','outer')]:
  tree=ast.parse(inspect.getsource(getattr(module,name)));fn=tree.body[0]
  if kind!='outer':
   start=next(i for i,n in enumerate(fn.body) if isinstance(n,ast.Assign) and any(isinstance(t,ast.Name) and t.id=='state' for t in n.targets))
   end=next(i for i,n in enumerate(fn.body) if isinstance(n,ast.Assign) and any(isinstance(t,ast.Name) and t.id=='results' for t in n.targets))
   margin="(.7 if volume_mode in ('robust','precision') else .45)" if kind=='retained' else '.45'
   prec="volume_mode in ('robust','precision')" if kind=='retained' else 'False'
   code=f'state = _execution_collect(feats,mzml_path,_targets,max_isotope,charges,ppm,extraction_mode,rt_min,rt_max,mz_min,mz_max,{margin},{prec},spacing_tolerance_mz,spacing_tolerance_ppm)'
   fn.body[start:end]=ast.parse(code).body
   loop=next(i for i,n in enumerate(fn.body) if isinstance(n,ast.For) and isinstance(n.iter,ast.Call) and isinstance(n.iter.func,ast.Name) and n.iter.func.id=='zip' and len(n.iter.args)==2 and all(isinstance(x,ast.Name) for x in n.iter.args) and [x.id for x in n.iter.args]==['feats','state'])
   native_loop=fn.body[loop]
   native_loop.target=ast.Tuple(elts=[ast.Name(id='feature_index',ctx=ast.Store()),native_loop.target],ctx=ast.Store())
   native_loop.iter=ast.Call(func=ast.Name(id='enumerate',ctx=ast.Load()),args=[native_loop.iter],keywords=[])
   native_loop.body[:0]=ast.parse('if _execution_reuse_result(s,results,area_profiles): continue').body
   final=next(i for i,n in enumerate(fn.body) if isinstance(n,ast.Assign) and any(isinstance(t,ast.Name) and t.id=='total' for t in n.targets))
   fn.body[final:final]=ast.parse('_execution_record_results(state,results,area_profiles)').body
  # Remove the native fallback ownership pass: collect() already applied it.
  if kind!='outer':
   fn.body=[node for node in fn.body if not (isinstance(node,ast.If) and any(isinstance(x,ast.ImportFrom) and x.module=='near_mass_ownership' for x in ast.walk(node)))]
  tree=Transform().visit(tree);ast.fix_missing_locations(tree)
  if kind=='outer':
   for node in ast.walk(tree):
    if isinstance(node,ast.If):
     for i,stmt in enumerate(node.body):
      if isinstance(stmt,ast.Assign) and any(isinstance(t,ast.Name) and t.id=='precision' for t in stmt.targets):
       node.body.insert(i,ast.parse('_execution_set_precision_mask(eligible)').body[0]);break
   ast.fix_missing_locations(tree)
  module.__dict__.update(_execution_collect=collect,_execution_neighbors=neighbors,_execution_set_precision_mask=set_precision_mask,
                         _execution_reuse_result=reuse_result,_execution_record_results=record_results)
  exec(compile(tree,'<v105 execution array adapter>','exec'),module.__dict__)
 native_quant=q._quantify_features_native
 native_call=[0]
 def timed_native(*args,**kwargs):
  from .integration_cache import stats as integration_stats
  before=integration_stats();start=time.perf_counter()
  try:return native_quant(*args,**kwargs)
  finally:
   native_call[0]+=1;after=integration_stats()
   print(f'VOLUME_NATIVE_CALL pass={native_call[0]} seconds={time.perf_counter()-start:.6f} '
         f'integrator_hits={after["hits"]-before["hits"]} integrator_misses={after["misses"]-before["misses"]}',flush=True)
 q._quantify_features_native=timed_native
 fn=rq.quantify_features
 def retained(*args,**kwargs):
  global _precision_mask
  try:return fn(*args,**kwargs)
  finally:
   _precision_mask=None
   _neighbor_cache.clear()
 rq.quantify_features=retained
 for name in ['_quantify_baseline','quantify_features']:
  target=getattr(q,name)
  def cleared(*args,_target=target,**kwargs):
   if _target is original['quantify']:reset_allocation_reuse()
   try:return _target(*args,**kwargs)
   finally:
    _neighbor_cache.clear()
    if _target is original['quantify']:reset_allocation_reuse()
  setattr(q,name,cleared)
 _INSTALLED=original
 return original
