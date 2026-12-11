"""Isolated desktop jobs with the selected user scoring threshold."""
from pathlib import Path
import json,sys,traceback
import numpy as np
import pandas as pd
from glycanextract.progress_io import write_progress

def display_rows(df,method):
 from glycanextract.gui.score_selection import score_mask
 mask=score_mask(df.score,method.get('score_threshold',0),method.get('score_operator','>'),
                 glycan=method.get('extraction_mode_type','Glycan')=='Glycan')
 if method.get('abs_height_enabled',False):mask &= pd.to_numeric(df.height,errors='coerce')>=float(method.get('min_height',0))
 out=df.loc[mask]
 if method.get('extraction_mode_type')=='Glyco-nucleoside':
  from .glyconuc_attribution import confirmation_mask
  out=out.loc[confirmation_mask(out)]
 if method.get('extraction_mode_type','Glycan')=='Glycan':out=out[(out.volume>0)&(out.peak_area>0)&(out.height>0)]
 return out

def audit_boundary_extensions(df, identity, rt, scans, ppm, trace):
 """Read-only interference flags; never reopen identity or alter quantitation."""
 columns=['feature_id','code','charge','rt','extension_side','extension_start',
          'extension_end','identity_rt_start','identity_rt_end','max_Mminus1',
          'Mminus1_to_identity_Mmax_pct','background_threshold',
          'longest_above_background_scans','review_required','action']
 records=[];cache={};original=identity.set_index('feature_id')
 def values(mz):
  if mz not in cache:cache[mz]=trace(scans,mz,ppm,'centroid_sum')[0]
  return cache[mz]
 for row in df.itertuples():
  old=original.loc[row.feature_id];left=float(old.m_minus1_checked_rt_start);right=float(old.m_minus1_checked_rt_end)
  start=float(row.peak_start_rt);end=float(row.peak_end_rt)
  if np.isfinite(row.quant_rt_start) and np.isfinite(row.quant_rt_end) and row.quant_rt_end>row.quant_rt_start:
   start=min(start,float(row.quant_rt_start));end=max(end,float(row.quant_rt_end))
  segments=[]
  if start<left-1e-9:segments.append(('left',start,left,(rt>=start-1e-9)&(rt<left-1e-9)))
  if end>right+1e-9:segments.append(('right',right,end,(rt>right+1e-9)&(rt<=end+1e-9)))
  if not segments:continue
  minus=values(row.theoretical_mz-1.00335483507/int(row.charge));mono=values(row.theoretical_mz)
  lo=int(np.searchsorted(rt,left-1e-9));hi=int(np.searchsorted(rt,right+1e-9,'right'));width=max(right-left,.15)
  outer_left=int(np.searchsorted(rt,left-width));outer_right=int(np.searchsorted(rt,right+width,'right'))
  flanks=np.concatenate((minus[outer_left:lo],minus[hi:outer_right]));base=float(np.median(flanks)) if len(flanks) else 0.
  noise=max(1.,1.4826*float(np.median(np.abs(flanks-base)))) if len(flanks) else 1.;threshold=base+3.*noise
  mono_max=float(np.max(mono[lo:hi],initial=0.))
  for side,a,b,mask in segments:
   y=minus[mask];maximum=float(np.max(y,initial=0.));longest=current=0
   for valid in y>threshold:
    current=current+1 if valid else 0;longest=max(longest,current)
   review=bool(maximum>.01*mono_max and longest>=3)
   records.append(dict(feature_id=row.feature_id,code=row.code,charge=row.charge,rt=row.rt,
     extension_side=side,extension_start=a,extension_end=b,identity_rt_start=left,
     identity_rt_end=right,max_Mminus1=maximum,
     Mminus1_to_identity_Mmax_pct=100.*maximum/mono_max if mono_max>0 else np.nan,
     background_threshold=threshold,longest_above_background_scans=longest,
     review_required=review,action='flag_only_identity_score_quantification_unchanged'))
 return pd.DataFrame(records,columns=columns)

from .run_state import isolated_job

@isolated_job
def run_job(config_path):
 cfg=json.loads(Path(config_path).read_text(encoding='utf8'))
 from .stage_timing import StageTiming
 timing=StageTiming();timing.install()
 if cfg.get('operation') in ('batch','combine'):
  from glycanextract.gui.batch_worker import run_batch_job
  return run_batch_job(config_path)
 out=Path(cfg['output_dir']);out.mkdir(parents=True,exist_ok=True)
 def emit(message):
  write_progress(out, message)
 def finish(result):
  if result.get('ok') and result.get('operation')=='detect':
   from glycanextract.gui.batch_worker import export_results_only
   with timing.stage('result_export'):result=export_results_only(result,cfg,out)
  result['stage_timings']=timing.save(out/'stage_timings.json',results_only=bool(cfg.get('results_only',False)))
  (out/'result.json').write_text(json.dumps(result,ensure_ascii=False),encoding='utf8')
 oldout,olderr=sys.stdout,sys.stderr
 log=(out/'worker.log').open('w',encoding='utf8',buffering=1)
 sys.stdout=log;sys.stderr=log
 try:
  from .input_formats import prepared_ms1_input
  from .near_mass_filter import configure_audit
  configure_audit(out/'near_mass_audit.csv')
  method=cfg['method'];method['ms2_min_relative_intensity_pct']=.1
  glyconuc=method.get('extraction_mode_type')=='Glyco-nucleoside'
  from .additional_search import expand_library,finalize_requests
  request_mode=method.get('extraction_mode_type','Glycan')
  if request_mode in ('Glycan','RNA'):
   selected_library,additional_requests=expand_library(cfg['library'],out/'analysis_library.csv',request_mode)
  else:selected_library,additional_requests=cfg['library'],[]
  ranges={k:None if method.get('full_rt',True) else float(method[k]) for k in ['rt_min','rt_max']}
  ranges.update({k:None if method.get('full_mz',True) else float(method[k]) for k in ['mz_min','mz_max']})
  if cfg.get('operation','detect')=='xic':
   df=pd.read_csv(cfg['results_csv'],dtype={'code':str});df=df[df.cache_index.isin(cfg['indices'])]
   emit('正在提取当前页色谱和 MS1 谱图…')
   with prepared_ms1_input(cfg['input']) as infile:
    from .scan_store import prime
    with timing.stage('mzml_read'):prime(infile,cfg.get('scan_cache_dir'))
   with timing.stage('display_xic'):cache=build_xics(infile,df,method,ranges,out,cfg['results_csv'])
   finish({'ok':True,'operation':'xic','cache':str(cache)});return 0
  emit('正在读取质谱数据…')
  from . import pipeline as p
  from .execution_adapter import install
  from dataclasses import asdict,fields
  install()
  if method.get('extraction_mode_type')=='RNA':
   return run_rna_job(cfg,out,method,ranges,emit,finish,selected_library,additional_requests)
  from .dia_peak_detection import policy_for_method
  from .fast_trace import install as install_fast_trace
  analysis_library=selected_library
  if glyconuc:
   from .glyco_nucleoside import load_library,ms1_library
   signatures=load_library(cfg['library'])
   analysis_library=str(ms1_library(signatures,out/'glyco_nucleoside_ms1_adapter.csv'))
  release_trace=install_fast_trace(p,analysis_library,tuple(range(1,int(method['max_charge'])+1)),float(method['ms1_mass_error_ppm']),include_m_minus1=not glyconuc)
  original_library=p.load_library
  def report_library(path):
   rows=original_library(path)
   class Library(list):
    def __iter__(self):
     for i,row in enumerate(super().__iter__()):
      emit(f'正在检测糖库：{i+1}/{len(self)}');yield row
   return Library(rows)
  p.load_library=report_library
  original_quant=p._quantify_selected_features
  def quant(*args,**kwargs):
   release_trace()
   emit(f'检测完成：{len(args[1]):,} 个候选；正在计算 Volume…')
   if glyconuc:
    from .glyconuc_attribution import quantify_confirmed
    return quantify_confirmed(original_quant,args,kwargs,signatures,method,out)
   return original_quant(*args,**kwargs)
  p._quantify_selected_features=quant
  with prepared_ms1_input(cfg['input'], include_ms2=method.get('extract_ms2_evidence',True)) as infile:
   from .scan_store import prime
   with timing.stage('mzml_read'):prime(infile,cfg.get('scan_cache_dir'))
   candidates=p.analyze(infile,analysis_library,ppm=float(method['ppm']),charges=tuple(range(1,int(method['max_charge'])+1)),min_height=float(method['min_height']) if method.get('abs_height_enabled') else 0.,relative_height_pct=float(method['relative_height_pct']) if method.get('rel_height_enabled') else 0.,score_threshold=float(method.get('score_threshold',0.)),apply_monoisotopic_guard=not glyconuc,max_isotope=int(method['max_isotope']),spacing_tolerance_mz=float(method['spacing_tolerance_mz']),spacing_tolerance_ppm=float(method['spacing_tolerance_ppm']),ms1_mass_error_ppm=float(method['ms1_mass_error_ppm']),peak_detection_policy=policy_for_method(method),near_mass_method=method,**ranges)
   table_start=__import__('time').perf_counter()
   df=pd.DataFrame([asdict(c) for c in candidates],columns=[f.name for f in fields(p.Candidate)]).sort_values('rt').reset_index(drop=True)
   df['feature_id']=np.arange(1,len(df)+1);df['cache_index']=np.arange(len(df));df['source_file']=Path(cfg['input']).name;df['library_file']=Path(cfg['library']).name
   timing.seconds['result_table']=__import__('time').perf_counter()-table_start
   if method.get('extract_ms2_evidence',True) or glyconuc:
    emit('正在读取全部 MS2 并匹配糖诊断离子…')
    from .ms2 import read_ms2
    from .diagnostics import annotate_features
    scans=read_ms2(infile)
    if glyconuc:
     from .glyconuc_attribution import attach_records
     df=attach_records(df,candidates)
    else:df=annotate_features(df,scans,method,emit,library_path=analysis_library)
    emit(f'MS2 完成：{len(scans):,} 个扫描')
   if additional_requests:
    if not method.get('extract_ms2_evidence',True):
     from .ms2 import read_ms2
     scans=read_ms2(infile)
    df=finalize_requests(df,additional_requests,scans,method,out,cfg['input'])
   # Identity decisions are final before integration-boundary repair. Record
   # the interval actually used by the completed core M-1 check separately;
   # widening an integration interval must not reopen candidate admission.
   if method.get('extraction_mode_type')=='Glycan':
    identity=df[['feature_id','code','charge','rt','score','peak_start_rt',
                 'peak_end_rt','quant_rt_start','quant_rt_end']].copy()
    valid_quant=(np.isfinite(identity.quant_rt_start) &
                 np.isfinite(identity.quant_rt_end) &
                 (identity.quant_rt_end>identity.quant_rt_start))
    identity['m_minus1_checked_rt_start']=np.where(valid_quant,
        np.minimum(identity.peak_start_rt,identity.quant_rt_start),identity.peak_start_rt)
    identity['m_minus1_checked_rt_end']=np.where(valid_quant,
        np.maximum(identity.peak_end_rt,identity.quant_rt_end),identity.peak_end_rt)
    identity['m_minus1_core_passed']=True
    identity.to_csv(out/'Identification_Evidence.csv',index=False,encoding='utf-8-sig')
    # Only the four approved boundary/quantification fields may change here.
    from .final_boundary import apply as apply_final_boundaries
    with timing.stage('final_boundary'):
     changed=apply_final_boundaries(infile,candidates,float(method['ppm']),'centroid_sum',out,
                                    float(method.get('spacing_tolerance_mz',.0015)),
                                    float(method.get('spacing_tolerance_ppm',15.)))
    lookup={(str(c.code),int(c.charge),float(c.rt)):c for c in candidates}
    df['_final_boundary']=False
    for row in changed:
     mask=(df.code.astype(str)==str(row['code'])) & (df.charge==row['charge']) & (df.rt==row['rt'])
     if int(mask.sum())!=1:raise RuntimeError('Final-boundary identity is not unique')
     c=lookup[(str(row['code']),int(row['charge']),float(row['rt']))]
     df.loc[mask,'_final_boundary']=True
     for field in ('peak_start_rt','peak_end_rt','peak_area','volume'):
      df.loc[mask,field]=getattr(c,field)
   # Expanded-area signals are audit-only, never another hard identity gate.
   if method.get('extraction_mode_type')=='Glycan':
    review_rt,review_scans=p.load_ms1(infile,ranges['rt_min'],ranges['rt_max'])
    review=audit_boundary_extensions(df,identity,review_rt,review_scans,
                                    float(method['ms1_mass_error_ppm']),p._trace)
    review.to_csv(out/'Boundary_Interference_Review.csv',index=False,encoding='utf-8-sig')
   # Do not run the core M-1 admission filter a second time on repaired
   # integration bounds. Its original result and checked interval are fixed.
   csv=out/'all_candidates.csv'
   with timing.stage('candidate_csv'):
    temporary=csv.with_suffix('.csv.partial')
    df.to_csv(temporary,index=False,encoding='utf-8-sig')
    temporary.replace(csv)
   cache=None
  emit(f'完成：{len(df):,} 个候选')
  finish({'ok':True,'operation':'detect','csv':str(csv),'cache':str(cache) if cache else None,'count':len(df),'method':method});return 0
 except Exception as exc:
  traceback.print_exc();finish({'ok':False,'error':str(exc),'log':str(out/'worker.log')});return 1
 finally:sys.stdout,sys.stderr=oldout,olderr;log.close()

def build_xics(path,df,method,ranges,out,results_csv=None):
 """Reuse the original display extractor on the current page only."""
 if 'instrument_mode' in df and df.instrument_mode.eq('RNA').all():
  from .rna_mode import rna_peak_rt
  if str(method.get('ms2_mode','DDA')).upper()!='DIA':
   df=df.copy();df['rt']=df.apply(rna_peak_rt,axis=1)
 from . import xic
 from .mzml import iter_ms1
 original=xic.iter_ms1
 def selected_scans(_):
  for rt,mz,intensity in iter_ms1(path):
   if ranges['rt_min'] is not None and rt<ranges['rt_min']:continue
   if ranges['rt_max'] is not None and rt>ranges['rt_max']:continue
   a=0 if ranges['mz_min'] is None else np.searchsorted(mz,ranges['mz_min'],'left')
   b=len(mz) if ranges['mz_max'] is None else np.searchsorted(mz,ranges['mz_max'],'right')
   yield rt,mz[a:b],intensity[a:b]
 xic.iter_ms1=selected_scans
 records=df.to_dict('records')
 boundary_file=Path(results_csv).parent/'final_boundaries.json' if results_csv else Path(out)/'final_boundaries.json'
 if boundary_file.exists():
  lookup={(str(d['code']),int(d['charge']),float(d['rt'])):d
          for d in json.loads(boundary_file.read_text(encoding='utf8'))['changed']}
  for record in records:
   correction=lookup.get((str(record['code']),int(record['charge']),float(record['rt'])))
   if correction:
    record['_final_boundary']=True
    record['_final_baseline']=correction
 display_ppm=(float(method.get('ms1_mass_error_ppm',method['ppm']))
              if method.get('extraction_mode_type')=='RNA' and str(method.get('ms2_mode','DDA')).upper()=='DIA'
              else float(method['ppm']))
 half_window=4.
 if method.get('extraction_mode_type')=='RNA':
  half_window=max([4.]+[max(abs(float(r.get('rna_display_rt_start',r['rt']))-float(r['rt'])),abs(float(r.get('rna_display_rt_end',r['rt']))-float(r['rt'])))+.1 for r in records])
 try:traces=xic.extract_feature_xics(path,records,ppm=display_ppm,rt_half_window=half_window,smooth_window=int(method.get('smooth_points',7)))
 finally:xic.iter_ms1=original
 if method.get('extraction_mode_type')=='RNA' and str(method.get('ms2_mode','DDA')).upper()=='DIA':
  from .rna_legacy_ecc import add_ms2_display_traces
  add_ms2_display_traces(path,records,traces,method)
 payload={'n':np.asarray([len(df)])}
 for index,trace in zip(df.cache_index,traces):
  for key in ['rt','raw','mono_raw','smooth','spec_mz','spec_int']:
   payload[f'{key}_{int(index)}']=trace[key]
  payload[f'spec_rt_{int(index)}']=np.asarray([trace['spec_rt']])
 # Prepare the unchanged display-only peak closure and continuous curve while
 # raw traces are already in memory. One contiguous array replaces tens of
 # thousands of individual ZIP reads during first paint and later filtering.
 from glycanextract.gui.peak_display import isolated_peak_trace,baseline_corrected_peak_trace,feature_bounds,continuous_trace
 from .rna_mode import rna_peak_rt
 ox=[];oy=[];offsets=[0]
 glycan_display=method.get('extraction_mode_type','Glycan')=='Glycan'
 for row,trace in zip(records,traces):
  x=np.asarray(trace['rt'],float);y=np.clip(np.asarray(trace['raw'],float),0,None)
  valid=np.isfinite(x)&np.isfinite(y);x=x[valid];y=y[valid]
  start,end=feature_bounds(row)
  apex=float(row.get('rna_display_apex_rt',rna_peak_rt(row))) if row.get('instrument_mode')=='RNA' else float(row['rt'])
  if glycan_display:
   from glycanextract.gui.peak_display import smoothed_glycan_trace
   x,y=smoothed_glycan_trace(x,y,start,end,row,int(method.get('smooth_points',7)),apex)
  elif row.get('instrument_mode')=='RNA':
   x,y=isolated_peak_trace(x,y,start,end,apex)
  elif row.get('instrument_mode')=='Glyco-nucleoside':
   from glycanextract.gui.peak_display import integrated_peak_trace
   x,y=integrated_peak_trace(x,y,start,end)
  else:
   if row.get('_final_baseline'):
    x,y=baseline_corrected_peak_trace(x,y,start,end,row['_final_baseline'])
   else:x,y=isolated_peak_trace(x,y,start,end,None if row.get('_final_boundary') else apex)
  if not glycan_display:x,y=continuous_trace(x,y)
  ox.append(x);oy.append(y);offsets.append(offsets[-1]+len(x))
 payload['overview_indices']=np.asarray(df.cache_index,dtype=np.int64)
 payload['overview_offsets']=np.asarray(offsets,dtype=np.int64)
 payload['overview_rt']=np.concatenate(ox) if ox else np.array([],dtype=float)
 payload['overview_intensity']=np.concatenate(oy) if oy else np.array([],dtype=float)
 if glycan_display:
  payload['overview_glycan_smoothing_version']=np.asarray([1],dtype=np.int64)
  payload['overview_glycan_smoothing_points']=np.asarray([int(method.get('smooth_points',7))],dtype=np.int64)
 target=out/'xic.npz';np.savez_compressed(target,**payload);return target

def run_rna_job(cfg,out,method,ranges,emit,finish,analysis_library=None,additional_requests=()):
 from .rna_mminus1 import settings
 settings(method)
 from . import pipeline as p
 from .rna_mode import extract_rna_with_glycan_ms1,annotate_rna_ms2
 from .input_formats import prepared_ms1_input
 from .ms2 import read_ms2
 from .fast_trace import install as install_fast_trace
 original=p.analyze
 def analyze(path,library,*args,**kwargs):
  release=install_fast_trace(p,library,kwargs.get('charges',(1,2,3)),float(kwargs.get('ms1_mass_error_ppm',kwargs.get('ppm',10))),include_m_minus1=False)
  try:return original(path,library,*args,**kwargs)
  finally:release()
 p.analyze=analyze
 emit('RNA：MS1检测 → MS2归属 → Volume/Peak Area定量…')
 with prepared_ms1_input(cfg['input'],include_ms2=method.get('extract_ms2_evidence',True)) as infile:
  df=extract_rna_with_glycan_ms1(infile,analysis_library or cfg['library'],method)
  if method.get('extract_ms2_evidence',True) and 'rna_quant_stage' not in df:
   emit('RNA：正在匹配 RNA Product m/z…');df=annotate_rna_ms2(df,read_ms2(infile),analysis_library or cfg['library'],method,method.get('rna_polarity','positive'))
  if additional_requests:
   from .additional_search import finalize_requests
   df=finalize_requests(df,additional_requests,read_ms2(infile),method,out,cfg['input'],'RNA')
  csv=out/'all_candidates.csv';df.to_csv(csv,index=False,encoding='utf-8-sig');cache=None
 finish({'ok':True,'operation':'detect','csv':str(csv),'cache':str(cache) if cache else None,'count':len(df),'method':method});return 0
