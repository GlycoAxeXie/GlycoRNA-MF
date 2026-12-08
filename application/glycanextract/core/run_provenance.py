"""Content fingerprints for reproducibility; no result-table schema changes."""
from pathlib import Path
import hashlib,json,os,platform,sys,time

def digest(path):
    h=hashlib.sha256()
    with open(path,'rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
    return h.hexdigest()

def file_info(path):
    p=Path(path).resolve()
    before=p.stat();sha=digest(p);after=p.stat()
    if (before.st_size,before.st_mtime_ns,before.st_ctime_ns,before.st_ino)!=(after.st_size,after.st_mtime_ns,after.st_ctime_ns,after.st_ino):
        raise RuntimeError('Input changed while creating the run snapshot: '+str(p))
    return dict(path=str(p),size=after.st_size,sha256=sha)

def begin(config_path):
    cfg=json.loads(Path(config_path).read_text(encoding='utf8'));out=Path(cfg['output_dir']);out.mkdir(parents=True,exist_ok=True)
    paths=cfg.get('inputs') or ([cfg['input']] if cfg.get('input') else [])
    inputs=[file_info(p) for p in paths];library=file_info(cfg['library']) if cfg.get('library') else None
    from .scan_store import register_identity
    for value in inputs:register_identity(value['path'],value['sha256'])
    app=Path(__file__).resolve().parents[2];h=hashlib.sha256()
    for p in sorted(app.rglob('*')):
        relative=p.relative_to(app)
        if p.is_file() and (p.suffix in ('.py','.joblib') or p.name in ('isotope_ratio_bounds.json','glycan_library.csv') or (p.suffix=='.csv' and relative.parts[0]=='glycan_libraries')):
            h.update(p.relative_to(app).as_posix().encode());h.update(bytes.fromhex(digest(p)))
    method=dict(cfg.get('method',{}));effective=dict(method)
    if cfg.get('operation','detect') in ('detect','rna_detect'):effective['ms2_min_relative_intensity_pct']=.1
    key=dict(input_sha256=[v['sha256'] for v in inputs],library_sha256=library['sha256'] if library else None,method=effective,software_sha256=h.hexdigest())
    record=dict(schema=1,inputs=inputs,library=library,requested_method=method,effective_method=effective,
                software_sha256=h.hexdigest(),run_fingerprint=hashlib.sha256(json.dumps(key,sort_keys=True).encode()).hexdigest(),
                python=sys.version,platform=platform.platform(),environment={k:os.environ.get(k) for k in ('PYTHONHASHSEED','OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','GE_NEAR_MASS_WORKERS')},
                status='running',started_unix=time.time())
    target=out/'Run_Manifest.json';write(target,record)
    return target,record

def write(target,record):
    temp=target.with_suffix('.json.partial');temp.write_text(json.dumps(record,ensure_ascii=False,indent=2),encoding='utf8');temp.replace(target)

def verify_inputs(receipt):
    _,record=receipt
    for value in record['inputs']+([record['library']] if record['library'] else []):
        if digest(value['path'])!=value['sha256']:
            raise RuntimeError('Input or library changed during analysis; discard this run and analyze the unchanged file again: '+value['path'])

def finish(receipt,success,error=None,status=None):
    target,record=receipt;record.update(status=status or ('success' if success else 'failed'),finished_unix=time.time())
    if error:record['error']=error
    write(target,record)
