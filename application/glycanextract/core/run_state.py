"""Isolate execution state between jobs; never change scientific rules."""
from contextlib import contextmanager
from functools import wraps
from threading import RLock
_LOCK=RLock()

def clear_caches():
    from . import execution_adapter as a, integration_cache as i, extraction_cache as e, scan_store as s
    from . import near_mass_ownership as o, ownership_cache as c, zero_anchor_recovery as z
    a._cache.clear();a._neighbor_cache.clear();a.reset_allocation_reuse();a._precision_mask=None
    i._CACHE.clear();i._BYTES=0;i.HITS=i.MISSES=0
    e._CACHE.clear();e._BYTES=0;e.HITS=e.MISSES=0
    s._MEMORY.clear();s._CONTENT.clear();o.begin_allocation();c.HITS=c.MISSES=0;z.EVENTS.clear()

@contextmanager
def job_state():
    with _LOCK:
        from . import pipeline as p, ms2, diagnostics, near_mass_filter as n, glycan_feature_identity as g, source_feature_reconcile as f, xic
        fields=[(p,k) for k in ('load_ms1','load_library','_trace','_quantify_selected_features','analyze')]
        fields += [(n,'assess'),(g,'group_charge_features'),(f,'reconcile'),(ms2,'read_ms2'),(diagnostics,'annotate_features'),(xic,'iter_ms1')]
        original=[(m,k,getattr(m,k)) for m,k in fields];audit=n._AUDIT_PATH
        clear_caches()
        try:yield
        finally:
            for m,k,value in original:setattr(m,k,value)
            n.configure_audit(audit)
            clear_caches()

def isolated_job(native):
    @wraps(native)
    def run(config_path):
        with job_state():
            from .run_provenance import begin,finish,verify_inputs
            receipt=begin(config_path)
            try:
                result=native(config_path)
            except SystemExit as exc:
                ok=exc.code in (None,0)
                if ok:verify_inputs(receipt)
                finish(receipt,ok,None if ok else 'SystemExit',status='stage_complete' if ok else 'failed')
                raise
            except BaseException as exc:
                finish(receipt,False,type(exc).__name__)
                raise
            if result==0:
                try:verify_inputs(receipt)
                except RuntimeError as exc:
                    from pathlib import Path
                    import json
                    (receipt[0].parent/'result.json').write_text(json.dumps(dict(ok=False,error=str(exc))),encoding='utf8')
                    finish(receipt,False,str(exc))
                    return 1
            finish(receipt,result==0)
            return result
    return run


def ensure_valid_model_execution(csv_path):
    """An execution error cannot silently become a different successful score set."""
    import pandas as pd
    header=pd.read_csv(csv_path,nrows=0)
    if 'calibration_status' not in header:return
    for chunk in pd.read_csv(csv_path,usecols=['calibration_status'],chunksize=10000):
        failed=chunk['calibration_status'].fillna('').astype(str).str.contains('MFE model unavailable:',regex=False)
        if failed.any():
            raise RuntimeError('MFE model execution failed; this run has not produced a comparable valid result. Retry after resolving the model/runtime error: '+str(chunk.loc[failed,'calibration_status'].iloc[0]))
