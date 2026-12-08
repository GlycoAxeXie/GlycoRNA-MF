"""Small CLI helpers shared by independent entry points."""
import argparse, json
from pathlib import Path

def parser(description):
    a=argparse.ArgumentParser(description=description)
    a.add_argument('--self-test',action='store_true',help='Run a lightweight self-test without mzML')
    return a

def save_json(path, data):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    path.write_text(json.dumps(data,ensure_ascii=False,indent=2),encoding='utf-8')
    return path

def run_worker(config):
    # Original unchanged worker pathway. It emits result.json and all_candidates.csv.
    from glycanextract.core.gui_worker import run_job
    import tempfile
    from pathlib import Path
    from ._common import save_json
    out=Path(config['output_dir']);out.mkdir(parents=True,exist_ok=True)
    f=save_json(out/'standalone_job.json',config)
    status=run_job(str(f))
    result=json.loads((out/'result.json').read_text(encoding='utf-8'))
    if status or not result.get('ok'):
        raise RuntimeError(result.get('error',f'Worker returned code {status}'))
    return result
