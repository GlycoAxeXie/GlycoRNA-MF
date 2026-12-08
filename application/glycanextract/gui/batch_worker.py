"""Sequential isolated file jobs and streaming combined Final export."""
from pathlib import Path
from glycanextract.core.candidate_io import read_candidates
import csv
import gc,json,os,signal,subprocess,sys,time,shutil
import pandas as pd
from glycanextract.progress_io import write_progress

def write_combined_excel(csv,abundance,target,progress):
    from openpyxl import Workbook
    from openpyxl.cell import WriteOnlyCell
    from openpyxl.styles import Font,PatternFill
    wb=Workbook(write_only=True)
    headers=list(pd.read_csv(csv,nrows=0).columns);part=0;count=0;sheet=None
    for chunk in pd.read_csv(csv,chunksize=10000,dtype={'Glycan Code':str,'RNA Code':str},low_memory=False):
        for row in chunk.itertuples(index=False,name=None):
            if sheet is None or count>=1048575:
                part+=1;count=0;sheet=wb.create_sheet('Results' if part==1 else f'Results {part}');sheet.freeze_panes='A2'
                cells=[]
                for name in headers:
                    cell=WriteOnlyCell(sheet,value=name);cell.font=Font(color='FFFFFF',bold=True);cell.fill=PatternFill('solid',fgColor='1F4E78');cells.append(cell)
                sheet.append(cells)
            cells=[]
            for name,value in zip(headers,row):
                cell=WriteOnlyCell(sheet,value=None if pd.isna(value) else value)
                if name in ('Glycan Score','RNA Score','MS1 Score','Isotope Distribution Score'):cell.number_format='0.00'
                elif name.endswith(' (%)'):cell.number_format='0.000000'
                cells.append(cell)
            sheet.append(cells);count+=1
        progress('正在写入合并 Excel…')
    if sheet is None:wb.create_sheet('Results').append(headers)
    sheet=wb.create_sheet('Abundance');df=pd.read_csv(abundance);sheet.append(list(df.columns))
    for row in df.itertuples(index=False,name=None):sheet.append(list(row))
    target=Path(target);temporary=target.with_name(target.name+'.partial');wb.save(temporary);temporary.replace(target)

def combine(records,library,method,target,progress=lambda x:None,selection=None):
    if method.get('extraction_mode_type')=='Glyco-nucleoside':
        from .glyconuc_exports import build_final,abundance,exchange
        from .score_selection import score_mask
        target=Path(target);frames=[]
        for record in records:
            df=read_candidates(record['csv'])
            df=df.loc[score_mask(df.score,float(method.get('score_threshold',0)),method.get('score_operator','>'))]
            if method.get('abs_height_enabled',False):
                df=df.loc[pd.to_numeric(df.height,errors='coerce').ge(float(method.get('min_height',0)))]
            for metric in ('height','volume','peak_area'):
                source=metric if metric in df else 'area' if metric=='peak_area' else 'quant_height' if metric=='height' else metric
                df=df.loc[pd.to_numeric(df[source],errors='coerce').gt(0)]
            frames.append(build_final(df,record['sample'],library))
        native=pd.concat(frames,ignore_index=True) if frames else build_final(pd.DataFrame(),'',library)
        target.parent.mkdir(parents=True,exist_ok=True)
        native.to_csv(target,index=False,encoding='utf-8-sig')
        abpath=target.with_name(target.stem+'_Abundance.csv')
        abundance(native).to_csv(abpath,index=False,encoding='utf-8-sig')
        for kind,suffix in (('glycandia','GlycanDIA'),('numo','NuMoFinder')):
            exchange(native,kind).to_csv(target.with_name(target.stem+'_'+suffix+'.csv'),index=False,encoding='utf-8-sig')
        return str(target),str(abpath)
    from .final_exports import build_final_table,build_rna_final_table,normalize_sample_name,summarize_abundance,write_abundance_csv
    import numpy as np
    target=Path(target);temporary=target.with_name(target.name+'.partial');written=False;subtype_totals=[]
    rna=method.get('extraction_mode_type')=='RNA'
    from .score_selection import selected_candidate_mask,filter_features,verify_export_scores
    selection=selection or {}
    abundance_path=target.with_name(target.stem+'_Abundance.csv')
    abundance_temporary=abundance_path.with_name(abundance_path.name+'.partial')
    abundance_written=False
    for i,record in enumerate(records):
        progress(f'合并结果 {i+1}/{len(records)}：{record["sample"]}')
        df=read_candidates(record['csv'])
        cutoff=float(method.get('score_threshold',0))
        op=method.get('score_operator','>')
        chosen = selected_candidate_mask(df, cutoff, op)
        df=df.loc[chosen].copy()
        from glycanextract.core.result_metrics import metric_values
        for metric in ('height','volume','peak_area'):df['_display_'+metric]=metric_values(df,metric)
        if method.get('abs_height_enabled',False):
            selected=df['_display_height'].ge(float(method.get('min_height',0.)))
            if 'additional_request' in df:selected|=df.additional_request.fillna(False).astype(bool)
            df=df.loc[selected].copy()
        for metric in ('height','volume','peak_area'):
            selected=df['_display_'+metric].gt(0)
            if 'additional_request' in df:selected|=df.additional_request.fillna(False).astype(bool)
            df=df.loc[selected].copy()
        if selection:
            for metric in ('height','volume','peak_area'):
                values=df['_display_'+metric];total=float(values.sum())
                df[metric+'_abundance_pct']=values/total*100 if total>0 else np.nan
            df=filter_features(df,selection.get('status_index',3),selection.get('search',''),
                               selection.get('list_rules',()))
        if df.empty:
            from .final_exports import FINAL_COLUMNS,RNA_FINAL_COLUMNS
            table=pd.DataFrame(columns=RNA_FINAL_COLUMNS if method.get('extraction_mode_type')=='RNA' else FINAL_COLUMNS)
        elif method.get('extraction_mode_type')=='RNA':table=build_rna_final_table(df,record['sample'],library)
        else:
            table=build_final_table(df,record['sample'],library,
                ms2_status=lambda r:'√' if int(r.get('ms2_matched_scans',0))>0 else '×',
                ms2_detail=lambda r:(int(r.get('ms2_matched_scans',0)),int(r.get('ms2_nearest_diagnostic_ions',0))))
        for key,choices in selection.get('column_filters',{}).items():
            if key not in table:
                raise ValueError(f'Combined export cannot apply filter on missing column: {key}')
            table=table.loc[table[key].map(lambda v:'' if pd.isna(v) else str(v)).isin(choices)]
        if len(table)!=len(df):
            if table.empty:
                table=table.iloc[:0].copy()
            else:
                chosen=df.drop_duplicates('feature_id').set_index('feature_id',drop=False).loc[table['Feature #'].tolist()].reset_index(drop=True)
                if rna:table=build_rna_final_table(chosen,record['sample'],library)
                else:table=build_final_table(chosen,record['sample'],library,
                    ms2_status=lambda r:'√' if int(r.get('ms2_matched_scans',0))>0 else '×',
                    ms2_detail=lambda r:(int(r.get('ms2_matched_scans',0)),int(r.get('ms2_nearest_diagnostic_ions',0))))
        if 'Sample' not in table.columns:
            raise ValueError('Final export missing Sample column')
        table['Sample']=record['sample']
        verify_export_scores(table,df,cutoff,op)
        export=table.copy();score='RNA Score' if 'RNA Score' in export else 'Glycan Score'
        export[score]=pd.to_numeric(export[score],errors='coerce').map(lambda v:f'{v:.2f}' if pd.notna(v) else '')
        if 'Isotope Distribution Score' in export:
            export['Isotope Distribution Score']=pd.to_numeric(
                export['Isotope Distribution Score'],errors='coerce').map(
                    lambda v:f'{v:.2f}' if pd.notna(v) else '')
        export.to_csv(temporary,index=False,encoding='utf-8-sig' if not written else 'utf-8',mode='a' if written else 'w',header=not written)
        written=True
        # Retain only a tiny subtype aggregate; never concatenate raw feature tables.
        if rna:
            from .rna_abundance import rna_peak_abundance,write_rna_abundance
            write_rna_abundance(rna_peak_abundance(table),abundance_temporary,append=abundance_written)
            abundance_written=True
        else:
            subtype='Glycan Subtype'
            sums=table.groupby(subtype)[['Height','Volume','Peak Area']].sum()
            for sub,row in sums.iterrows():
                subtype_totals.append({'Sample':record['sample'],subtype:sub,'Height':float(row['Height']),'Volume':float(row['Volume']),'Peak Area':float(row['Peak Area'])})
        del df,table,export;gc.collect()
    if not written:raise ValueError('No successful input files to combine')
    temporary.replace(target)
    if rna:
        abundance_temporary.replace(abundance_path)
        return str(target),str(abundance_path)
    subtype='RNA Subtype' if method.get('extraction_mode_type')=='RNA' else 'Glycan Subtype'
    aggregate=pd.DataFrame(subtype_totals,columns=['Sample',subtype,'Height','Volume','Peak Area'])
    abundance=summarize_abundance(aggregate,library)
    # Empty successful samples must still be present as zero columns.
    for record in records:
        col=record['sample']+' (%)'
        if col not in abundance:abundance[col]=0.
    abundance_path=target.with_name(target.stem+'_Abundance.csv');write_abundance_csv(abundance,abundance_path)
    return str(target),str(abundance_path)

def export_results_only(result,cfg,out):
    """Export completed candidates through the existing Final/abundance route."""
    from glycanextract.core.run_state import ensure_valid_model_execution
    ensure_valid_model_execution(result['csv'])
    if not cfg.get('results_only',False):return result
    from .final_exports import normalize_sample_name
    record=dict(input=cfg['input'],sample=normalize_sample_name(Path(cfg['input']).stem),csv=result['csv'],count=result['count'])
    final,abundance=combine([record],cfg['library'],cfg['method'],Path(out)/'Final.csv')
    result.update(final_csv=final,abundance_csv=abundance)
    return result

def run_batch_job(config_path):
    cfg=json.loads(Path(config_path).read_text());out=Path(cfg['output_dir']);out.mkdir(parents=True,exist_ok=True)
    def emit(message):
        write_progress(out, message)
    def finish(result):(out/'result.json').write_text(json.dumps(result,ensure_ascii=False),encoding='utf-8')
    if cfg['operation']=='combine':
        try:
            excel=Path(cfg['target']).suffix.lower()=='.xlsx'
            result,abundance=combine(cfg['records'],cfg['library'],cfg['method'],out/'Combined_Final.csv' if excel else cfg['target'],emit,cfg.get('selection'))
            if excel:write_combined_excel(result,abundance,cfg['target'],emit)
            finish({'ok':True,'operation':'combine','combined_file':cfg['target'],'combined_csv':result,'abundance_csv':abundance});return 0
        except Exception as e:finish({'ok':False,'error':str(e)});return 1
    records=[];errors=[];sample_status=[];used={};child=None
    def stop_child():
        if child is None or child.poll() is not None:return
        if os.name=='nt':subprocess.run(['taskkill','/PID',str(child.pid),'/T','/F'],capture_output=True)
        else:
            try:os.killpg(child.pid,signal.SIGTERM)
            except ProcessLookupError:pass
        try:child.wait(timeout=2)
        except subprocess.TimeoutExpired:child.kill();child.wait()
    def stop(signum,frame):stop_child();raise SystemExit(1)
    if hasattr(signal,'SIGTERM'):signal.signal(signal.SIGTERM,stop)
    from .final_exports import normalize_sample_name
    for index,path in enumerate(cfg['inputs']):
        if (out/'cancel.request').exists():finish({'ok':False,'cancelled':True});return 1
        folder=out/f'sample_{index+1:03d}';folder.mkdir(exist_ok=True)
        sample=normalize_sample_name(Path(path).stem);used[sample]=used.get(sample,0)+1
        if used[sample]>1:sample+=f' [file {index+1}]'
        child_method=dict(cfg['method'])
        job=dict(results_only=bool(cfg.get('results_only',False)),input=path,library=cfg['library'],method=child_method,operation='rna_detect' if cfg['method'].get('extraction_mode_type')=='RNA' else 'detect',output_dir=str(folder))
        jp=folder/'job.json';jp.write_text(json.dumps(job))
        emit(f'队列 {index+1}/{len(cfg["inputs"])}：{Path(path).name}')
        args=[sys.executable,'--worker',str(jp)]
        if not getattr(sys,'frozen',False):args.insert(1,str(Path(__file__).resolve().parents[2]/'app.py'))
        with (folder/'process.log').open('w') as log:
            child=subprocess.Popen(args,stdout=log,stderr=log,start_new_session=os.name!='nt')
            (out/'active_worker.json').write_text(json.dumps({'pid':child.pid,'input':path}),encoding='utf-8')
            while child.poll() is None:
                if (out/'cancel.request').exists():stop_child();finish({'ok':False,'cancelled':True});return 1
                try:emit(f'{index+1}/{len(cfg["inputs"])} {Path(path).name} | '+json.loads((folder/'progress.json').read_text(encoding='utf-8'))['message'])
                except (OSError,ValueError,KeyError):pass
                time.sleep(.2)
        try:
            result=json.loads((folder/'result.json').read_text(encoding='utf-8'))
            if child.returncode or not result.get('ok'):raise RuntimeError(result.get('error','Worker failed'))
            records.append(dict(input=path,sample=sample,csv=result['csv'],cache=result.get('cache'),count=result['count']))
            sample_status.append((path, sample, 'success', result['count'], ''))
        except Exception as e:
            reason = str(e)
            if not (folder/'result.json').is_file():
                reason = (folder/'process.log').read_text(encoding='utf-8',errors='replace').strip()[-2000:] or reason
            errors.append({'input':path,'error':reason})
            sample_status.append((path, sample, 'failed', None, reason))
        child=None
    status_dir = Path(cfg.get('export_dir') or out)
    try:
        status_dir.mkdir(parents=True, exist_ok=True)
        status_file = status_dir / 'Batch_Status.csv'
        temporary = status_file.with_suffix('.csv.partial')
        with temporary.open('w', encoding='utf-8-sig', newline='') as stream:
            writer = csv.writer(stream)
            writer.writerow(['Input', 'Sample', 'Status', 'Candidate Count', 'Error'])
            writer.writerows(sample_status)
        os.replace(temporary, status_file)
    except OSError as exc:
        finish(dict(ok=False, error=str(exc), records=records, errors=errors))
        return 1
    if not records:finish({'ok':False,'error':'All input files failed: '+json.dumps(errors,ensure_ascii=False)});return 1
    try:
        combined,abundance=combine(records,cfg['library'],cfg['method'],out/'Combined_Final.csv',emit)
        if cfg.get('export_dir'):
            target_dir=Path(cfg['export_dir']);target_dir.mkdir(parents=True,exist_ok=True)
            for source,name in [(combined,'Combined_Final.csv'),(abundance,'Combined_Abundance.csv')]:
                target=target_dir/name;temp=target_dir/(name+'.partial')
                shutil.copyfile(source,temp);os.replace(temp,target)
                if name=='Combined_Final.csv':combined=str(target)
                else:abundance=str(target)
        finish({'ok':True,'operation':'batch','status_csv':str(status_file),'records':records,'errors':errors,'combined_csv':combined,'abundance_csv':abundance,'count':sum(x['count'] for x in records)});return 0
    except Exception as e:finish({'ok':False,'error':str(e),'records':records,'errors':errors});return 1
