"""Independent multi-file Results Only export; unchanged batch worker handles merging."""
from ._common import parser,run_worker

def main():
    a=parser(__doc__);a.add_argument('--config',help='Batch job JSON (operation batch, inputs, library, method, output_dir)');x=a.parse_args()
    if x.self_test:
        from glycanextract.gui.batch_worker import run_batch_job,combine
        assert callable(run_batch_job) and callable(combine)
        print('Batch/combined export core import OK');return
    if not x.config:a.error('--config required')
    import json
    from pathlib import Path
    cfg=json.loads(Path(x.config).read_text(encoding='utf-8'));cfg['operation']='batch';cfg['results_only']=True
    print(json.dumps(run_worker(cfg),ensure_ascii=False,indent=2))
if __name__=='__main__':main()
