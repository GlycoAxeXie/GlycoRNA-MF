"""Independent Glycan MS1/MS2 full pipeline via the unchanged official job worker."""
from ._common import parser,run_worker

def main():
    a=parser(__doc__);a.add_argument('--config',help='Original worker JSON with input, library, method, output_dir');x=a.parse_args()
    if x.self_test:
        from glycanextract.core.pipeline import analyze,load_library
        assert callable(analyze) and callable(load_library)
        print('Glycan core import OK');return
    if not x.config:a.error('--config required')
    import json
    from pathlib import Path
    cfg=json.loads(Path(x.config).read_text(encoding='utf8'));cfg['operation']='detect'
    cfg['method']['extraction_mode_type']='Glycan'
    print(json.dumps(run_worker(cfg),ensure_ascii=False,indent=2))
if __name__=='__main__':main()
