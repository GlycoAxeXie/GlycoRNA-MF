"""Independent RNA MS1/MS2 ownership pipeline via the unchanged official job worker."""
from ._common import parser,run_worker

def main():
    a=parser(__doc__);a.add_argument('--config',help='Original worker JSON with input, library, method, output_dir');x=a.parse_args()
    if x.self_test:
        from glycanextract.core.rna_mode import extract_rna_with_glycan_ms1,annotate_rna_ms2
        assert callable(extract_rna_with_glycan_ms1) and callable(annotate_rna_ms2)
        print('RNA core import OK');return
    if not x.config:a.error('--config required')
    import json
    from pathlib import Path
    cfg=json.loads(Path(x.config).read_text(encoding='utf8'));cfg['operation']='rna_detect'
    cfg['method']['extraction_mode_type']='RNA'
    print(json.dumps(run_worker(cfg),ensure_ascii=False,indent=2))
if __name__=='__main__':main()
