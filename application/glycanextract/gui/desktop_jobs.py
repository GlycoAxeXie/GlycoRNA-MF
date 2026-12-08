"""Run existing RNA stages in fresh processes to release raw spectra before integration."""
from pathlib import Path
import json,sys,subprocess,pickle,types,traceback


def main(config_path,phase=None):
    cfg=json.loads(Path(config_path).read_text(encoding='utf8'));out=Path(cfg['output_dir']);out.mkdir(parents=True,exist_ok=True)
    if phase is None:
        from glycanextract.core.run_provenance import begin
        parent_receipt=begin(config_path)
    from glycanextract.progress_io import write_progress
    checkpoint=out/'rna_assignment.pkl'
    if phase=='assign':
        from glycanextract.core import rna_mode,fast_trace
        def cache_budget(code):
            return code.replace(co_consts=tuple(cache_budget(c) if isinstance(c,types.CodeType) else 1_500_000_000 if type(c) is int and c==512_000_000 else c for c in code.co_consts))
        fast_trace.install.__code__=cache_budget(fast_trace.install.__code__)
        def save(df,mzml,method):
            with checkpoint.open('wb') as f:pickle.dump(df,f,protocol=5)
            raise SystemExit(0)
        rna_mode.quantify_assigned_rna=save
        from glycanextract.core.gui_worker import run_job
        return run_job(config_path)
    if phase=='quant':
        import numpy as np,pandas as pd
        from glycanextract.core.execution_adapter import install
        from glycanextract.core.input_formats import prepared_ms1_input
        from glycanextract.core.rna_mode import quantify_assigned_rna
        from glycanextract.core.gui_worker import build_xics
        install();method=cfg['method']
        from glycanextract.core.rna_mminus1 import settings
        from glycanextract.core.near_mass_filter import configure_audit
        settings(method);configure_audit(out/'near_mass_audit.csv')
        with checkpoint.open('rb') as f:df=pickle.load(f)
        write_progress(out,'RNA: native Volume / Peak Area integration')
        with prepared_ms1_input(cfg['input'],include_ms2=True) as source:
            df=quantify_assigned_rna(df,source,method)
            for key in ['feature_id','cache_index']:
                if key not in df:df[key]=np.arange(len(df))+(1 if key=='feature_id' else 0)
            target=out/'all_candidates.csv';df.to_csv(target,index=False,encoding='utf-8-sig');cache=None
        from .batch_worker import export_results_only
        result=export_results_only(dict(ok=True,operation='detect',csv=str(target),cache=None,count=len(df),method=method),cfg,out)
        (out/'result.json').write_text(json.dumps(result),encoding='utf8');checkpoint.unlink(missing_ok=True)
        from glycanextract.core.run_provenance import finish
        manifest=out/'Run_Manifest.json'
        if manifest.exists():finish((manifest,json.loads(manifest.read_text(encoding='utf8'))),True)
        return 0
    # The parent owns child lifetimes. Cancel kills the complete process tree.
    app=Path(__file__).resolve().parents[2]/'app.py'
    for stage in ['assign','quant']:
        args=([sys.executable] if getattr(sys,'frozen',False) else [sys.executable,str(app)])+['--rna-stage',str(config_path),stage]
        with (out/(stage+'.log')).open('w',encoding='utf8') as log:
            result=subprocess.run(args,stdout=log,stderr=subprocess.STDOUT)
        if result.returncode:
            error=(out/(stage+'.log')).read_text(encoding='utf8')[-3000:]
            (out/'result.json').write_text(json.dumps(dict(ok=False,error='RNA '+stage+' failed: '+error)),encoding='utf8');return result.returncode
        if stage=='assign' and not checkpoint.exists():
            # No MS1 candidate reaches RNA quantitation. The assignment worker
            # has already exported the empty result or Additional status rows.
            result_file=out/'result.json'
            if result_file.is_file() and json.loads(result_file.read_text(encoding='utf8')).get('ok'):
                from glycanextract.core.run_provenance import finish,verify_inputs
                try:verify_inputs(parent_receipt)
                except RuntimeError as exc:
                    result_file.write_text(json.dumps(dict(ok=False,error=str(exc))),encoding='utf8')
                    finish(parent_receipt,False,str(exc));return 1
                finish(parent_receipt,True)
                return 0
            (out/'result.json').write_text(json.dumps(dict(ok=False,error='RNA assignment produced no checkpoint or successful result')),encoding='utf8')
            return 1
    from glycanextract.core.run_provenance import finish,verify_inputs
    try:verify_inputs(parent_receipt)
    except RuntimeError as exc:
        (out/'result.json').write_text(json.dumps(dict(ok=False,error=str(exc))),encoding='utf8')
        finish(parent_receipt,False,str(exc));return 1
    finish(parent_receipt,True)
    return 0
