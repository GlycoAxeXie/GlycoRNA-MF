from glycanextract.core.resources import default_rna_library
from glycanextract.core.candidate_io import read_candidates
"""Nonblocking result loading, bounded sequential batch input and combined export."""
from pathlib import Path
import json,sys
import pandas as pd
from PySide6 import QtCore,QtWidgets

class ResultLoader(QtCore.QThread):
    ready=QtCore.Signal(object)
    failed=QtCore.Signal(str)
    def __init__(self,path,parent=None,mode='Glycan'):super().__init__(parent);self.path=path;self.mode=mode
    def run(self):
        try:
            df=read_candidates(self.path,self.mode,include_baseline=True).sort_values('rt').reset_index(drop=True)
            if 'instrument_mode' in df and df.instrument_mode.eq('RNA').all():
                from glycanextract.core.rna_feature_identity import consolidate_rna_quant_features
                df=consolidate_rna_quant_features(df).reset_index(drop=True)
            self.ready.emit(df)
        except Exception as e:self.failed.emit(str(e))

class BatchUIMixin:
    def _initialize_batch_ui(self):
        self._input_files=[];self._batch_result=None;self._loading_results=False;self._loader_generation=0;self._load_threads=[]
        self._sample_selector=QtWidgets.QComboBox();self._sample_selector.activated.connect(self._batch_sample_chosen);self._sample_selector.setVisible(False)
        self._sample_selector.setToolTip(self._t('Select the sample whose MS1 chromatogram should be displayed.', '选择需要查看 MS1 色谱图的样品。'))
        self._view_selected_sample=QtWidgets.QPushButton(self._t('Load selected MS1', '加载所选 MS1'))
        self._view_selected_sample.setVisible(False)
        self._view_selected_sample.clicked.connect(lambda: self._batch_sample_chosen(self._sample_selector.currentIndex()))
        self._results_only_toggle=QtWidgets.QCheckBox(self._t('Results only (skip automatic spectrum rendering)', '仅计算结果（跳过自动谱图渲染）'))
        self._results_only_toggle.setChecked(False)
        self._results_only_toggle.setToolTip(self._t('Does not change detection, MS2 extraction, score, or quantitation. Only disables automatic GUI results/spectrum loading.', '不改变峰检测、MS2 提取、评分和定量，仅跳过自动加载大量候选和谱图。'))
        self._batch_status_label=QtWidgets.QLabel('')
        self._batch_status_label.setTextFormat(QtCore.Qt.PlainText)
        self._batch_status_label.setWordWrap(True)
        layout=self.table.parentWidget().layout()
        controls=QtWidgets.QWidget();bar=QtWidgets.QHBoxLayout(controls);bar.setContentsMargins(3,2,3,2)
        bar.addWidget(self._results_only_toggle);bar.addWidget(self._sample_selector);bar.addWidget(self._view_selected_sample);bar.addStretch(1)
        layout.insertWidget(0,self._batch_status_label)
        layout.insertWidget(0,controls)

    def _choose_multiple_inputs(self):
        paths,_=QtWidgets.QFileDialog.getOpenFileNames(self,self._t('Open one or more mzML files','打开一个或多个 mzML 文件'),'','mzML files (*.mzML *.mzml *.MZML)')
        if not paths:return
        from glycanextract.core.input_formats import validate_mzml_path
        try:
            for path in paths:validate_mzml_path(path)
        except (ValueError,OSError) as exc:
            QtWidgets.QMessageBox.warning(self,self._t('Invalid input','输入文件无效'),str(exc));return
        self._input_files=list(dict.fromkeys(paths));self.current_mzml=self._input_files[0];self._batch_result=None;self._sample_selector.hide();self._view_selected_sample.hide();self._batch_status_label.setText('')
        self.ms2_scans=None;self.ms2_loaded_path=None;self.ms2_status_by_key={}
        self._loader_generation+=1
        if self.cache is not None:self.cache.close();self.cache=None
        if hasattr(self,'all_df'):del self.all_df
        self.df=pd.DataFrame();self._filtered_df=pd.DataFrame();self._analysis_config=None
        self.table.setRowCount(0);self.chrom.clear();self.spec.clear();self.ms1_compare_plot.clear();self.ms2_plot.clear();self.ms2_peak_table.setRowCount(0);self.ms2_evidence.clear();self.ms2_scan_select.clear()
        self.setWindowTitle('GlycoRNA-MF')
        self.statusBar().showMessage(f'{len(self._input_files)} input file(s) selected; Run Analysis starts the background queue.')

    def _run_input_queue(self):
        if not self._inline_parameters_valid() or self.jobs.running or self._loading_results:return
        if not self.current_mzml:self._choose_mzml()
        if not self.current_mzml:return
        files=self._input_files or [self.current_mzml]
        from glycanextract.core.input_formats import validate_mzml_path
        try:
            for path in files:validate_mzml_path(path)
        except (ValueError,OSError) as exc:
            QtWidgets.QMessageBox.warning(self,self._t('Invalid input','输入文件无效'),str(exc));return
        if not self._validate_instrument_choice():return
        if self.method.get('extraction_mode_type')=='Glyco-nucleoside':
            from .glyconuc_library_editor import active_library_path
            library=getattr(self,'_glyconuc_input_library',None) or active_library_path()
            if not library:
                QtWidgets.QMessageBox.warning(self,self._t('Input required','需要输入库'),
                    self._t('Create a five-column Glyco-nucleoside library first.','请先在界面建立五列复合分子库。'));return
            from glycanextract.core.glyco_nucleoside import load_library
            try:load_library(library)
            except Exception as exc:
                QtWidgets.QMessageBox.warning(self,self._t('Invalid Input','输入库无效'),str(exc));return
        elif self.method.get('extraction_mode_type')=='RNA':
            library=getattr(self,'_rna_input_library',None) or str(default_rna_library())
        else:
            library=self._require_library()
            if library is None:return
        cfg=dict(library=str(library),method=dict(self.method),results_only=bool(self._results_only_toggle.isChecked()))
        if len(files)>1:
            # Once per batch choose a persistent destination; results remain available even if GUI closes.
            folder=QtWidgets.QFileDialog.getExistingDirectory(self,self._t('Choose directory for combined results', '选择合并结果保存目录'),str(Path(files[0]).parent))
            if not folder:return
            from datetime import datetime
            export_dir=Path(folder)/'GlycoRNA-EX_Batch_Results'/datetime.now().strftime('%Y%m%d_%H%M%S_%f')
            cfg.update(operation='batch',inputs=files,export_dir=str(export_dir),results_only=bool(self._results_only_toggle.isChecked()))
        else:cfg.update(operation='rna_detect' if self.method.get('extraction_mode_type')=='RNA' else 'detect',input=files[0])
        self._pending_config=cfg;self._start_job(cfg)

    def _handle_job_success(self,result):
        if result['operation']=='combine':
            self.statusBar().showMessage('Combined results saved: '+result.get('combined_file',result['combined_csv']));return
        if result['operation']=='batch':
            self._batch_result=result;self._batch_method=dict(self._pending_config['method']);self._batch_library=self._pending_config['library']
            self._sample_selector.blockSignals(True);self._sample_selector.clear()
            for record in result['records']:self._sample_selector.addItem(record['sample'])
            self._sample_selector.blockSignals(False);self._sample_selector.show();self._view_selected_sample.show()
            failures = result.get('errors', [])
            succeeded = len(result['records'])
            if failures:
                summary = self._t(
                    f'Partial batch: {succeeded} succeeded, {len(failures)} failed. Combined tables include successful samples only.',
                    f'批处理部分成功：{succeeded} 个成功，{len(failures)} 个失败。合并表仅包含成功样本。')
            else:
                summary = self._t(f'Batch complete: all {succeeded} samples succeeded.',
                                  f'批处理完成：全部 {succeeded} 个样本成功。')
            details = [summary]
            for failure in failures:
                sample = failure.get('sample') or Path(failure['input']).name
                reason = failure['error'].strip().splitlines()
                details.append(f"{sample} — {reason[-1] if reason else self._t('Worker failed', '任务失败')}")
            details.extend([self._t('Combined results: ', '合并结果：') + result['combined_csv'],
                            self._t('Combined abundance: ', '合并丰度：') + result['abundance_csv']])
            if result.get('status_csv'):
                details.append(self._t('Sample status: ', '逐样本状态：') + result['status_csv'])
            self._batch_status_label.setText('\n'.join(details))
            self.statusBar().showMessage(summary)
            # Results-only is the default. The optional view mode restores the
            # historical behavior of opening the first sample after completion.
            if not self._pending_config.get('results_only',True):
                self._batch_sample_chosen(0)
            return
        if result['operation']=='detect':
            if self._pending_config.get('results_only',False):
                self.statusBar().showMessage(self._t('Results only complete: ','仅计算结果完成：')+result.get('final_csv',result['csv']))
                self.results_ready.emit(result);return
            self._load_single_result_async(result,dict(self._pending_config));return
        self._apply_single_result(result)

    def _batch_sample_chosen(self,index):
        if not self._batch_result or index<0:return
        record=self._batch_result['records'][index];self.current_mzml=record['input']
        cfg=dict(operation='detect',input=record['input'],library=self._batch_library,method=self._batch_method)
        self._load_single_result_async(dict(ok=True,operation='detect',csv=record['csv'],cache=record.get('cache'),count=record['count']),cfg)

    def _load_single_result_async(self,result,cfg):
        self._loader_generation+=1;generation=self._loader_generation;self._loading_results=True
        self._set_inline_busy(True);self.run_action.setEnabled(False);self.open_action.setEnabled(False);self._sample_selector.setEnabled(False);self.cancel_action.setEnabled(False)
        self.statusBar().showMessage('Loading results in background…')
        thread=ResultLoader(result['csv'],self,cfg['method'].get('extraction_mode_type','Glycan'));self._load_threads.append(thread)
        def ready(df):
            if generation!=self._loader_generation:return
            self._prefetched_df=df;self._pending_config=cfg
            try:self._apply_single_result(result)
            except Exception as exc:failed(str(exc));return
            self._loading_results=False;self._job_stopped(False)
            if self._batch_result:self.statusBar().showMessage(f'Batch complete: {len(self._batch_result["records"])} succeeded, {len(self._batch_result["errors"])} failed. Combined results ready; choose Export.')
            self.results_ready.emit(result)
        def failed(message):
            if generation!=self._loader_generation:return
            self._loading_results=False;self._job_stopped(False)
            QtWidgets.QMessageBox.warning(self,'Result loading failed',message)
        thread.ready.connect(ready);thread.failed.connect(failed)
        def cleanup():
            if thread in self._load_threads:self._load_threads.remove(thread)
            thread.deleteLater()
        thread.finished.connect(cleanup);thread.start()

    def _export_batch_csv(self):
        self._export_batch_table('csv')

    def _export_batch_excel(self):
        self._export_batch_table('xlsx')

    def _export_batch_table(self,format):
        if not self._batch_result:
            QtWidgets.QMessageBox.information(self,'Combined results','Run two or more input files first.');return
        path,_=QtWidgets.QFileDialog.getSaveFileName(self,'Save combined results','GlycoRNA-EX_Combined_Final.'+format,'Excel (*.xlsx)' if format=='xlsx' else 'CSV (*.csv)')
        if path:
            selection=dict(status_index=self.result_filter.currentIndex(),search=self.list_search.text(),
                           list_rules=list(self.list_rules),
                           column_filters={key:list(values) for key,values in self._column_filters.items()})
            self._start_job(dict(operation='combine',records=self._batch_result['records'],
                                 library=self._batch_library,method=dict(self.method),
                                 selection=selection,target=path))
