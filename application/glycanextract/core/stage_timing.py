from time import perf_counter
from contextlib import contextmanager
import json
class StageTiming:
 def __init__(self):self.seconds={};self.calls={};self.started=perf_counter()
 @contextmanager
 def stage(self,name):
  start=perf_counter()
  try:yield
  finally:self.seconds[name]=self.seconds.get(name,0)+perf_counter()-start;self.calls[name]=self.calls.get(name,0)+1
 def wrap(self,module,name,label):
  native=getattr(module,name)
  def timed(*a,**kw):
   with self.stage(label):return native(*a,**kw)
  setattr(module,name,timed)
 def install(self):
  from . import pipeline as p,ms2,diagnostics,near_mass_filter,glycan_feature_identity,source_feature_reconcile
  self.wrap(p,'load_ms1','ms1_array_index');self.wrap(p,'_quantify_selected_features','volume')
  self.wrap(near_mass_filter,'assess','near_mass_assessment')
  self.wrap(glycan_feature_identity,'group_charge_features','charge_grouping')
  self.wrap(source_feature_reconcile,'reconcile','source_reconcile')
  native=p.analyze
  def analyze(*a,**kw):
   subdivisions=('volume','ms1_array_index','near_mass_assessment','charge_grouping','source_reconcile')
   excluded=sum(self.seconds.get(k,0) for k in subdivisions);start=perf_counter()
   try:return native(*a,**kw)
   finally:self.seconds['ms1_detection_score_ownership']=self.seconds.get('ms1_detection_score_ownership',0)+perf_counter()-start-(sum(self.seconds.get(k,0) for k in subdivisions)-excluded)
  p.analyze=analyze;self.wrap(ms2,'read_ms2','ms2_read');self.wrap(diagnostics,'annotate_features','ms2_annotation')
 def save(self,path,**extra):
  from .integration_cache import stats
  extra['integration_cache']=stats()
  from .extraction_cache import stats
  extra['extraction_cache']=stats()
  from .ownership_cache import stats
  extra['ownership_query_cache']=stats()
  result=dict(seconds=self.seconds,calls=self.calls,total_seconds=perf_counter()-self.started,**extra);path.write_text(json.dumps(result,indent=2));return result
