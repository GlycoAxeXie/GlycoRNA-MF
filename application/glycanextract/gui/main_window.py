from glycanextract.core.resources import default_rna_library
from PySide6 import QtCore, QtGui, QtWidgets
import pyqtgraph as pg
import pandas as pd, numpy as np
import json, zipfile, tempfile, shutil
from pathlib import Path
from html import escape
import colorsys
from .branding import APP_NAME

BLUE='#d9ecff'; HEADER='#8fc2f2'; BORDER='#6f9fc8'; GRID='#d7d7d7'

def _lighten_color(color, amount=0.55):
    """Return a pale fill color blended toward white; keep outline color unchanged."""
    q = QtGui.QColor(color)
    amount = max(0.0, min(1.0, float(amount)))
    return QtGui.QColor(
        round(q.red() * (1.0 - amount) + 255 * amount),
        round(q.green() * (1.0 - amount) + 255 * amount),
        round(q.blue() * (1.0 - amount) + 255 * amount),
        q.alpha(),
    )

class ScientificAxisItem(pg.AxisItem):
    def tickStrings(self, values, scale, spacing):
        return [f'{float(v):.2e}' for v in values]

from .ms2_display import MS2DisplayMixin

from .confirmed_gui import ConfirmedGUIMixin,FeatureTableWidget
from .batch_ui import BatchUIMixin
from .three_column_layout import ThreeColumnLayoutMixin
from .result_filtering import ResultFilteringMixin

class LegacyMainWindow(QtWidgets.QMainWindow):
    results_ready=QtCore.Signal(dict)

    def __init__(self, result_csv=None, xic_cache=None):
        super().__init__(); self._language_pairs={}; self.lang=str(QtCore.QSettings('GlycanExtract','GlycanExtract').value('language','zh')); self.lang=self.lang if self.lang in ('en','zh') else 'en'; self.setWindowTitle(APP_NAME); self.resize(1900,1000)
        self.df=pd.DataFrame(); self.cache=None; self.curves=[]; self.fills=[]; self.labels=[]; self.label_levels=[]; self.color_overrides={}
        self.ms2_scans=None; self.ms2_loaded_path=None; self.ms2_status_by_key={}; self._ms2_display_cache={}; self._ms2_cache_ready=False; self.ms2_converted_path=None; self.current_mzml=None; self.current_library=None; self.library_name=''; self.library_count=0; self.library_source=''; self.method={'ion':'+H','charges':[1,2,3],'max_charge':3,'max_isotope':8,'ppm':10.0,'full_rt':True,'full_mz':True,'score_operator':'>','rt_min':0.0,'rt_max':60.0,'mz_min':100.0,'mz_max':3000.0,'spacing_tolerance_mz':0.0015,'spacing_tolerance_ppm':15.0,'ms1_mass_error_ppm':10.0,'abs_height_enabled':False,'min_height':0.0,'rel_height_enabled':False,'relative_height_pct':0.0,'score_threshold':0.0,'ms2_mode':'DDA','dda_ms2_window_min':1.0,'dia_ms2_window_sec':10.0,'ms2_precursor_ppm':20.0,'ms2_fragment_ppm':20.0,'ms2_min_relative_intensity_pct':.1,'instrument_vendor':'Auto','extraction_mode_type':'Glycan','rna_charge_min':1,'rna_charge_max':1,'rna_polarity':'positive','extract_ecc':True,'extract_ms2_evidence':True,'smooth_points':7,'high_threshold':80.0}; self.method.update(near_mass_ratio_auto=True,near_mass_ratio_min=0.,near_mass_ratio_max=100.,rna_mminus1_ratio_max=.01,rna_mminus1_background_sigma=3.,rna_mminus1_consecutive_scans=3); self.display_options={'decimals':3,'fill':True,'fill_alpha':95,'labels':True,'vertical_labels':True,'label_rt':True,'line_width':1.6}; self._apply_theme(); self._build(); self._apply_three_column_layout(); self._initialize_batch_ui(); self._restore_or_default_library(); self.open_action.triggered.connect(self._choose_mzml); self.run_action.triggered.connect(self._run_analysis)
        from .job_controller import JobController
        self.jobs=JobController(self); self.jobs.progress.connect(self._show_job_progress); self.jobs.succeeded.connect(self._job_success); self.jobs.failed.connect(self._job_failure); self.jobs.stopped.connect(self._job_stopped)
        self._job_operation=None; self._analysis_config=None; self._page=0; self._page_size=200
        if result_csv: self.load_results(result_csv, xic_cache)

    def _t(self,en,zh):
        # Register UI labels, not scientific data, so that language switching
        # never changes internal method keys or CSV column names.
        self._language_pairs[str(en)]=str(zh)
        self._language_pairs[str(zh)]=str(en)
        return zh if self.lang=='zh' else en

    def _set_language(self,lang):
        """Switch UI labels immediately; retain scientific values and jobs."""
        if lang not in ('en','zh'):
            return
        previous=self.lang
        if previous==lang:
            self._sync_live_language()
            return
        self.lang=lang
        QtCore.QSettings('GlycanExtract','GlycanExtract').setValue('language',lang)
        from .ui_language import translate_window
        translate_window(self,previous,lang)
        self._sync_live_language()
        self.statusBar().showMessage(self._t('Language changed to English.', '界面已切换为中文。'))

    def _sync_live_language(self):
        """Refresh plot and model-view text that the QWidget translator cannot see."""
        if hasattr(self,'_language_buttons'):
            self._language_buttons[0].setText('Chinese' if self.lang=='en' else '中文')
        if hasattr(self,'table'):
            for column,en,zh in ((0,'Show','显示'),(1,'Color','颜色')):
                self.table.model().setHeaderData(column,QtCore.Qt.Horizontal,en if self.lang=='en' else zh)
        shown=sorted(getattr(self,'_plotted_rows',set()))
        if hasattr(self,'chrom'):
            if len(shown)==1 and shown[0]<len(getattr(self,'df',())):
                row=self.df.iloc[shown[0]]
                label='Chromatogram' if self.lang=='en' else '色谱图'
                scan='scan' if self.lang=='en' else '扫描'
                self.chrom.setTitle(f'{label} | {row.code} | z={int(row.charge)} | {scan} {self._feature_display_rt(row):.4f} min')
            elif shown:
                self.chrom.setTitle(('Chromatogram | displayed peaks: ' if self.lang=='en' else '色谱图 | 当前显示峰数：')+str(len(shown)))
            else:self.chrom.setTitle('Molecular Feature Chromatogram' if self.lang=='en' else '分子特征色谱图')
        if hasattr(self,'ms1_compare_plot'):
            self.ms1_compare_plot.setLabel('left','Relative intensity' if self.lang=='en' else '相对强度','%')
            title=self.ms1_compare_plot.getPlotItem().titleLabel.text or ''
            for zh,en in (('扫描','scan'),('实测 ↑ / 理论 ↓','Observed ↑ / Theoretical ↓'),('正在加载选中峰的 MS1 谱图…','Loading selected MS1 spectrum…')):
                title=title.replace(zh,en) if self.lang=='en' else title.replace(en,zh)
            if title:self.ms1_compare_plot.setTitle(title)
        if hasattr(self,'ms2_plot'):
            self.ms2_plot.setLabel('left','Relative Abundance' if self.lang=='en' else '相对丰度','%')
            self.ms2_plot.setLabel('bottom','m/z')
        if hasattr(self,'ms2_scan_select'):
            selector=self.ms2_scan_select;current=selector.currentIndex();selector.blockSignals(True)
            for i in range(selector.count()):
                label=selector.itemText(i)
                for zh,en in (('前体离子','precursor'),('诊断离子','diagnostic ions'),('隔离窗口','isolation window'),('未报告','not reported')):
                    label=label.replace(zh,en) if self.lang=='en' else label.replace(en,zh)
                selector.setItemText(i,label)
            selector.setCurrentIndex(current);selector.blockSignals(False)

    def _show_job_progress(self,message):
        from .ui_language import translate_progress
        translated=translate_progress(message,self.lang)
        self.statusBar().showMessage(translated)
        if getattr(self,'_run_timer_panel',None) and self._run_timer_panel.started is not None:
            self._run_timer_panel.stage.setText(translated)

    def _builtin_libraries(self):
        import sys
        base=Path(getattr(sys,'_MEIPASS',Path(__file__).resolve().parents[2]))
        names={'N-Glycans Hua (original)': 'N-Glycans-Hua.csv',
               'N-Human': 'N-Human.csv', 'N-Mouse': 'N-Mouse.csv',
               'N-Plant': 'N-Plant.csv', 'O-Glycan': 'O-Glycan.csv',
               'O-Glycan (reduced)': 'O-Glycan (reduced).csv',
               'N-Human (D2)': 'N-Human (D2).csv',
               'N-Human-23,26-DH': 'N-Human-23,26-DH.csv',
               'N-Human-23,26': 'N-Human-23,26.csv'}
        return {name:base/'glycan_libraries'/filename for name,filename in names.items()}

    def _select_builtin_library(self,name):
        try:self._set_library(self._builtin_libraries()[name],'builtin')
        except Exception as e:QtWidgets.QMessageBox.critical(self,self._t('Built-in library error','内置糖库错误'),str(e))

    def _default_library_path(self):
        import sys
        return Path(getattr(sys,'_MEIPASS',Path(__file__).resolve().parents[2]))/'glycan_libraries'/'N-Human.csv'

    def _restore_or_default_library(self):
        """Restore the user's last external library when it still exists.

        The bundled library is only a fallback. Moving an external library to D:/ or
        another drive is fully supported; the absolute path is persisted in QSettings.
        """
        settings=QtCore.QSettings('GlycanExtract','GlycanExtract')
        builtin=str(settings.value('builtin_library','') or '').strip()
        if builtin=='N-Human-23,26 (corrected, no DH)':
            builtin='N-Human-23,26';settings.setValue('builtin_library',builtin)
        if not settings.value('default_library_nhuman_v106',False,type=bool):
            if builtin=='N-Glycans Hua (original)':
                builtin='N-Human'
                settings.setValue('builtin_library',builtin)
            settings.setValue('default_library_nhuman_v106',True)
        if builtin in self._builtin_libraries():
            try:
                self._set_library(self._builtin_libraries()[builtin],'builtin',silent=True,persist=False)
                return
            except Exception:pass
        saved=str(settings.value('library_path','') or '').strip()
        if saved and Path(saved).exists():
            try:
                self._set_library(saved,'external',silent=True,persist=False)
                return
            except Exception:
                pass
        self._use_default_library(silent=True)

    def _validate_library(self,path,require_five_columns=False):
        from glycanextract.core.pipeline import load_library
        path=Path(path)
        if not path.exists(): raise ValueError(self._t('Library file does not exist: ','糖库文件不存在：')+str(path))
        if require_five_columns:
            import csv
            required=('Glycan Code','Glycan Composition','Glycan Subtype','Glycan Formula','Neutral Mass')
            with path.open(encoding='utf-8-sig',newline='') as stream:
                header=next(csv.reader(stream),[])
            missing=[name for name in required if name not in header]
            if missing:raise ValueError(self._t('Custom library must contain five columns: ','自定义糖库必须包含五列：')+', '.join(required)+self._t('\nMissing: ','\n缺少：')+', '.join(missing))
        rows=load_library(path)
        if not rows: raise ValueError(self._t('No readable library entries. A valid neutral mass and glycan name/code are required.','糖库中没有可解析的条目。需要可解析的中性质量 Mass 和糖型名称/代码。'))
        masses=np.asarray([r[3] for r in rows],float)
        if not np.all(np.isfinite(masses)) or np.any(masses<=0): raise ValueError(self._t('Library contains an invalid mass.','糖库包含无效 Mass。'))
        return rows

    def _set_library(self,path,source='external',silent=False,persist=True):
        rows=self._validate_library(path,require_five_columns=(source=='external')); self.current_library=str(Path(path).resolve()); self.library_name=Path(path).name; self.library_count=len(rows); self.library_source=source
        if persist:
            settings=QtCore.QSettings('GlycanExtract','GlycanExtract')
            if source=='external':
                settings.setValue('library_path',self.current_library)
                settings.remove('builtin_library')
            elif source=='builtin':
                settings.remove('library_path')
                selected=next((k for k,v in self._builtin_libraries().items() if v.resolve()==Path(self.current_library)),None)
                if selected:settings.setValue('builtin_library',selected)
        self._sync_inline_library()
        if hasattr(self,'library_status'): self.library_status.setText(self._t(f'Library: {self.library_name}  |  {self.library_count} compounds  |  {"built-in" if source=="builtin" else "external" if source=="external" else "project snapshot"}',f'当前糖库：{self.library_name}  |  {self.library_count} compounds  |  {"内置" if source=="builtin" else "外部" if source=="external" else "项目快照"}'))
        if not silent: self.statusBar().showMessage(self._t(f'Library loaded: {self.library_name} ({self.library_count} compounds)',f'糖库已载入：{self.library_name}（{self.library_count} 条）'))

    def _use_default_library(self,checked=False,silent=False):
        try: self._set_library(self._builtin_libraries()['N-Human'],'builtin',silent=silent)
        except Exception as e:
            if not silent: QtWidgets.QMessageBox.critical(self,self._t('Default library error','默认糖库错误'),str(e))

    def _choose_library(self):
        path,_=QtWidgets.QFileDialog.getOpenFileName(self,self._t('Import / change library','导入 / 更换糖库'),'','Glycan libraries (*.csv);;All files (*)')
        if not path:return
        try: self._set_library(path,'external')
        except Exception as e: QtWidgets.QMessageBox.critical(self,self._t('Library import failed','糖库导入失败'),str(e))

    def _show_library(self):
        if not self.current_library: return
        try:
            rows=self._validate_library(self.current_library)
            dlg=QtWidgets.QDialog(self); dlg.setWindowTitle(self._t('Current library - ','当前糖库 - ')+self.library_name); dlg.resize(820,600); lay=QtWidgets.QVBoxLayout(dlg)
            lay.addWidget(QtWidgets.QLabel(f'{self.library_name}  |  {len(rows)} compounds\n{self.current_library}'))
            import csv
            with open(self.current_library, encoding='utf-8-sig', newline='') as f:
                reader=csv.DictReader(f)
                required=['Glycan Code','Glycan Composition','Glycan Subtype','Glycan Formula','Neutral Mass']
                standard=reader.fieldnames is not None and all(col in reader.fieldnames for col in required)
                display_rows=list(reader) if standard else []
            if standard:
                t=QtWidgets.QTableWidget(len(display_rows),5)
                t.setHorizontalHeaderLabels(required)
                for i,record in enumerate(display_rows):
                    for j,col in enumerate(required):
                        t.setItem(i,j,QtWidgets.QTableWidgetItem(str(record.get(col,''))))
            else:
                t=QtWidgets.QTableWidget(min(len(rows),1000),4)
                t.setHorizontalHeaderLabels(['Code','Library name','Description','Mass'])
                for i,(code,name,desc,mass) in enumerate(rows[:1000]):
                    for j,v in enumerate([code,name,desc,f'{mass:.6f}']):
                        t.setItem(i,j,QtWidgets.QTableWidgetItem(str(v)))
            t.resizeColumnsToContents(); t.horizontalHeader().setStretchLastSection(True); lay.addWidget(t)
            bb=QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.Close); bb.rejected.connect(dlg.reject); bb.clicked.connect(dlg.accept); lay.addWidget(bb); dlg.exec()
        except Exception as e: QtWidgets.QMessageBox.critical(self,self._t('Library error','糖库错误'),str(e))

    def _edit_library(self):
        if self.method.get('extraction_mode_type')=='Glyco-nucleoside':
            from .glyconuc_library_editor import GlyconucLibraryEditor
            source=getattr(self,'_glyconuc_input_library',None)
            try:dlg=GlyconucLibraryEditor(source,self)
            except Exception as exc:
                QtWidgets.QMessageBox.warning(self,self._t('Invalid library','数据库无效'),str(exc));return
            dlg.exec()
            if dlg.saved_path:
                self._glyconuc_input_library=dlg.saved_path;self._sync_inline_library()
            return
        from glycanextract.gui.library_editor_dialog import LibraryEditorDialog
        if self.method.get('extraction_mode_type')=='RNA':
            from glycanextract.core.resources import default_rna_library
            source=getattr(self,'_rna_input_library',None) or str(default_rna_library())
            dlg=LibraryEditorDialog(source,[default_rna_library()],self,mode='RNA')
            if dlg.exec()==QtWidgets.QDialog.Accepted and dlg.saved_path:
                self._rna_input_library=str(dlg.saved_path)
                QtCore.QSettings('GlycanExtract','GlycanExtract').setValue('rna_custom_library',self._rna_input_library)
                self._sync_inline_library()
            return
        dlg=LibraryEditorDialog(self.current_library,self._builtin_libraries().values(),self,mode='Glycan')
        if dlg.exec()==QtWidgets.QDialog.Accepted and dlg.saved_path:
            try:self._set_library(dlg.saved_path,'external')
            except Exception as exc:QtWidgets.QMessageBox.critical(self,self._t('Library editor','糖库编辑器'),str(exc))

    def _require_library(self):
        if not self.current_library:
            QtWidgets.QMessageBox.warning(self,self._t('No library selected','未选择糖库'),self._t('Import a library or select a built-in library first.','请先在“糖库”菜单导入糖库，或明确选择内置默认糖库。')); return None
        try: self._validate_library(self.current_library,require_five_columns=(self.library_source=='external')); return Path(self.current_library)
        except Exception as e:
            QtWidgets.QMessageBox.critical(self,self._t('Library unavailable','糖库不可用'),str(e)+self._t('\n\nAnalysis stopped; the default library was not substituted.','\n\n分析已停止；不会自动切换到默认糖库。')); return None

    def _choose_mzml(self):
        self._choose_multiple_inputs()

    def _validate_instrument_choice(self):
        from glycanextract.core.instrument import detect_vendor_from_mzml
        chosen=self.method.get('instrument_vendor','Auto')
        actual=detect_vendor_from_mzml(self.current_mzml)
        if chosen not in ('Auto','Generic mzML') and actual not in ('Unknown',chosen):
            QtWidgets.QMessageBox.warning(self,'Instrument mismatch',f'Selected {chosen}, but mzML metadata indicates {actual}. Change the source instrument or choose Auto.')
            return False
        self.resolved_instrument=actual if chosen in ('Auto','Generic mzML') else chosen
        return True

    def _run_rna_analysis(self):
        # Use the existing isolated queue and the original mzML source for
        # MS1, MS2 and XIC extraction.
        if self.method.get('extraction_mode_type')!='RNA':
            self.method['glycan_ms2_min_relative_intensity_pct']=self.method.get('ms2_min_relative_intensity_pct',.1)
            self.method['ms2_min_relative_intensity_pct']=self.method.get('rna_ms2_min_relative_intensity_pct',.1)
        self.method['extraction_mode_type']='RNA'
        return self._run_input_queue()

    def _feature_display_rt(self,row):
        from glycanextract.core.rna_mode import rna_peak_rt
        return rna_peak_rt(row) if row.get('instrument_mode')=='RNA' else float(row.rt)

    def _row_key(self,row):
        return (round(float(row.rt),5),round(float(row.observed_mz),5),str(row.code),int(row.charge))

    def _ms2_status_for_row(self,row):
        if row.get('instrument_mode')=='RNA' and 'rna_ms2_matched_scans' in row:return '√' if int(row.get('rna_ms2_matched_scans',0))>0 else '×'
        if bool(row.get('ms2_evidence_loaded',False)):
            return '√' if int(row.get('ms2_matched_scans',0))>0 else '×'
        if self.ms2_scans is None:return '—'
        return '√' if self._ms2_status_detail(row)[0]>0 else '×'

    def _ms2_status_detail(self,row):
        if bool(row.get('ms2_evidence_loaded',False)):
            return (int(row.get('ms2_matched_scans',0)),int(row.get('ms2_nearest_diagnostic_ions',0)))
        if self.ms2_scans is None:return (0,0)
        return self.ms2_status_by_key.get(self._row_key(row),(0,0))

    def _cache_ms2_statuses(self):
        if self.ms2_scans is None or not hasattr(self,'all_df') or self.all_df.empty:return
        from glycanextract.core.diagnostics import MS2Index,annotate_features
        if not isinstance(self.ms2_scans,MS2Index):self.ms2_scans=MS2Index(self.ms2_scans)
        self._ms2_display_cache={}
        is_rna=('instrument_mode' in self.all_df and self.all_df.instrument_mode.eq('RNA').all())
        is_glyconuc=('instrument_mode' in self.all_df and self.all_df.instrument_mode.eq('Glyco-nucleoside').all())
        if is_glyconuc:
            from glycanextract.core.glyco_nucleoside import load_library
            from glycanextract.core.glyconuc_attribution import display_record
            library=getattr(self,'_results_library',None) or getattr(self,'_glyconuc_input_library',None)
            entries={entry['name']:entry for entry in load_library(library)}
            for _,row in self.all_df.iterrows():
                recorded=str(row.get('glyconuc_scan_id',''))
                source=self.ms2_scans.by_id(recorded) if recorded and hasattr(self.ms2_scans,'by_id') else []
                self._ms2_display_cache[self._row_key(row)]=display_record(row,source[0],entries[str(row.code)],self.method) if source and str(row.code) in entries else []
        elif is_rna:
            from glycanextract.core.rna_mode import annotate_rna_ms2,quantify_assigned_rna,rna_peak_rt
            from glycanextract.core.input_formats import prepared_ms1_input
            config=getattr(self,'_analysis_config',None) or getattr(self,'_pending_config',None)
            if not config or not config.get('input'):
                raise ValueError(self._t('Updating RNA MS2 assignment requires the original input file. Run analysis again.','RNA MS2归属更新需要原始输入文件，请重新运行分析。'))
            with prepared_ms1_input(config['input']) as infile:
                assigned=annotate_rna_ms2(self.all_df,self.ms2_scans,self._results_library,self.method,self.method.get('rna_polarity','positive'),mzml_path=infile)
                self.all_df=quantify_assigned_rna(assigned,infile,self.method)
            # Cache display spectra for every RNA feature now. Selecting another
            # row only displays these cached matches; it never reparses or rematches.
            from glycanextract.core.ms2 import match_feature
            for _,r in self.all_df.iterrows():
                rt=float(rna_peak_rt(r)); mz=float(r.get('theoretical_mz',r.observed_mz))
                matches=match_feature(self.ms2_scans,rt,mz,mode=self.method.get('ms2_mode','DDA'),dda_minutes=float(self.method.get('dda_ms2_window_min',1)),dia_seconds=float(self.method.get('dia_ms2_window_sec',10)),precursor_ppm=float(self.method.get('ms2_precursor_ppm',20)),fragment_ppm=float(self.method.get('ms2_fragment_ppm',20)),min_relative_intensity=float(self.method.get('rna_ms2_min_relative_intensity_pct',self.method.get('ms2_min_relative_intensity_pct',.1)))/100.)
                # RNA display follows the confirmed nearest-single-MS2 rule.
                matches=matches[:1]
                for item in matches:item['fragments']=self._rna_display_fragments(item['scan'],r);item['rna_evidence']=True
                self._ms2_display_cache[self._row_key(r)]=matches
        else:
            self.all_df=annotate_features(self.all_df,self.ms2_scans,self.method,display_cache=self._ms2_display_cache,library_path=getattr(self,'_results_library',None) or self.current_library)
        self._ms2_cache_ready=True

    def _draw_ms1_comparison(self):
        self._draw_mirror_isotopes()

    def _run_analysis(self):
        self._run_input_queue()

    def _start_job(self,config):
        if config['operation']!='xic':
            if not getattr(self,'_run_timer_panel',None):
                from .run_timer import RunTimerPanel
                self._run_timer_panel=RunTimerPanel(self)
            self._run_timer_panel.begin()
        if not getattr(self,'_scan_cache_dir',None):self._scan_cache_dir=tempfile.mkdtemp(prefix='GlycanExtract_scans_');self.jobs.directories.append(Path(self._scan_cache_dir))
        config.setdefault('scan_cache_dir',self._scan_cache_dir)
        self._set_inline_busy(True);self._sample_selector.setEnabled(False)
        self._job_operation=config['operation'];self.mode.setEnabled(False)
        for action in self._main_toolbar.actions():action.setEnabled(False)
        self.run_action.setEnabled(False);self.cancel_action.setEnabled(True);self.menuBar().setEnabled(False);self.open_action.setEnabled(False)
        self.statusBar().showMessage(self._t('Starting background detection…','正在启动后台检测…') if config['operation']=='detect' else self._t('Extracting current-page chromatograms…','正在提取当前页色谱…'))
        self.jobs.start(config)

    def _job_success(self,result):
        if not getattr(self,'_closing',False):self._handle_job_success(result)

    def _apply_single_result(self,result):
        if result['operation']=='detect':
            self._analysis_config=dict(self._pending_config)
            self._results_library=str(self._pending_config['library'])
            self.color_overrides={};self.ms2_scans=None;self.ms2_status_by_key={};self._ms2_display_cache={};self._ms2_cache_ready=False;self.ms2_loaded_path=None;self._page=0
            self.load_results(result['csv'],result.get('cache'))
            self.statusBar().showMessage(self._t(f"Complete: {result['count']:,} candidates; {len(self._filtered_df):,} currently filtered.",f"完成：{result['count']:,} 个候选，当前筛选 {len(self._filtered_df):,} 个。"));QtCore.QTimer.singleShot(0,self._autoload_ms2_once)
        else:
            if self.cache is not None:self.cache.close()
            self.cache=np.load(result['cache']);self._last_xic_cache=result['cache']
            self._render_dataframe(self._filtered_df.iloc[self._page*self._page_size:(self._page+1)*self._page_size].reset_index(drop=True))
            self.statusBar().showMessage(self._t('Chromatogram extraction complete.','色谱提取完成。'))
            if getattr(self,'_pending_svg',None):
                path,rows=self._pending_svg;self._pending_svg=None;self._write_overview_svg(path,rows);self.statusBar().showMessage(self._t(f'SVG exported: {path} ({len(rows)} filtered peaks)',f'SVG 已导出：{path}（{len(rows)} 个筛选峰）'))

    def _job_failure(self,message):
        if getattr(self,'_closing',False):return
        from .ui_language import translate_progress
        message=translate_progress(message,self.lang)
        self._pending_svg=None;self.statusBar().showMessage(self._t('Task failed: ','任务失败：')+message)
        QtWidgets.QMessageBox.critical(self,'GlycoRNA-EX',message)

    def _job_stopped(self,cancelled):
        if getattr(self,'_run_timer_panel',None):self._run_timer_panel.finish(cancelled)
        if self._loading_results:return
        self._set_inline_busy(False);self._sample_selector.setEnabled(True)
        self.mode.setEnabled(True)
        for action in self._main_toolbar.actions():action.setEnabled(True)
        self.run_action.setEnabled(True);self.cancel_action.setEnabled(False);self.menuBar().setEnabled(True);self.open_action.setEnabled(True)
        if cancelled:
            self._pending_svg=None;self.statusBar().showMessage(self._t('Cancelled; previous results remain available.','已取消；之前的结果仍保留。'))
        self._job_operation=None

    def _change_page(self,delta):
        if self.jobs.running or self._loading_results:return
        pages=max(1,(len(getattr(self,'_filtered_df',[]))+self._page_size-1)//self._page_size)
        self._page=max(0,min(pages-1,self._page+delta));self._show_result_page()

    def _show_result_page(self):
        self._render_dataframe(self._filtered_df.reset_index(drop=True))

    def _append_visible_rows(self,value):
        pass

    def _open_column_filter(self,pos):
        col=self.table.horizontalHeader().logicalIndexAt(pos)
        if col<0 or not hasattr(self,'_filtered_df'):return
        header=self.table.horizontalHeaderItem(col)
        title=header.text() if header else f'Column {col}'
        source=self._score_pool()
        columns=self._filterable_column_names()
        key=columns[col] if col<len(columns) else None
        if not key or key not in source.columns:return
        series=source[key].fillna('').astype(str)
        vals=series.value_counts().index.tolist()
        menu=QtWidgets.QMenu(self)
        clear=menu.addAction(self._t('All values','全部值'));clear.triggered.connect(lambda k=key:self._set_column_filter(k,None))
        if len(vals)>150:
            search=menu.addAction(self._t('Search value…','搜索值…'))
            search.triggered.connect(lambda k=key,t=title:self._ask_column_value(k,t))
        else:
            menu.addSeparator()
            for value in vals:
                a=menu.addAction(str(value)[:75]);a.setCheckable(True)
                a.setChecked(value in self._column_filters.get(key,set(vals)))
                a.triggered.connect(lambda checked,k=key,v=value:self._toggle_column_value(k,v,checked))
        menu.exec(self.table.horizontalHeader().mapToGlobal(pos))

    def _filterable_column_names(self):
        return [None,None,'code','rt','observed_mz','charge','height','height_abundance_pct','volume','volume_abundance_pct','peak_area','peak_area_abundance_pct','peak_start_rt','peak_end_rt','score','acceptance_status',None,'ms2', 'glycan_diagnostic_ion_types','neuac_diagnostic_ions','neugc_diagnostic_ions','ms2_selected_diagnostic_peak_count']

    def _set_column_filter(self,key,values):
        if values is None:self._column_filters.pop(key,None)
        else:self._column_filters[key]=set(values)
        self._refresh_result_view()

    def _toggle_column_value(self,key,value,checked):
        source=self._score_pool()
        choices=self._column_filters.get(key,set(source[key].fillna('').astype(str).unique()))
        if checked:choices.add(value)
        else:choices.discard(value)
        self._set_column_filter(key,choices)

    def _ask_column_value(self,key,title):
        value,ok=QtWidgets.QInputDialog.getText(self,self._t('Column filter','列筛选'),title)
        if ok:self._set_column_filter(key,{value})

    def _request_page_xics(self):
        if self.jobs.running or self._loading_results or not self._analysis_config or self.df.empty:return
        config=dict(self._analysis_config,operation='xic',results_csv=self._last_result_path,indices=[int(x) for x in self.df.cache_index])
        self._start_job(config)

    def closeEvent(self,event):
        if self.jobs.running or any(t.isRunning() for t in self._load_threads):
            self._closing=True;self._loader_generation+=1;event.ignore()
            self.jobs.cancel();[t.requestInterruption() for t in self._load_threads];self.hide()
            QtCore.QTimer.singleShot(100,self.close)
            return
        if self.cache is not None:self.cache.close()
        super().closeEvent(event)

    def _apply_theme(self):
        pg.setConfigOption('background','w'); pg.setConfigOption('foreground','#17212b'); pg.setConfigOptions(antialias=True)
        self.setStyleSheet('''
        QMainWindow,QWidget{background:#f4f7fa;color:#17212b;font-family:"Segoe UI","Microsoft YaHei";font-size:10pt}
        QMenuBar{background:#ffffff;border-bottom:1px solid #d8e0e8;padding:2px} QMenuBar::item:selected{background:#e8f1fa;border-radius:4px}
        QMenu{background:#ffffff;border:1px solid #cfd9e3;padding:5px} QMenu::item{padding:6px 28px 6px 22px} QMenu::item:selected{background:#e7f1fb;color:#0d4775}
        QToolBar{background:#ffffff;border:0;border-bottom:1px solid #d5dee7;spacing:6px;padding:6px}
        QToolButton{background:#f7fafc;border:1px solid #ccd7e2;border-radius:5px;padding:5px 10px;font-weight:600} QToolButton:hover{background:#e8f2fb;border-color:#7aa8cf}
        QPushButton{background:#f8fafc;border:1px solid #b9c7d5;border-radius:5px;padding:6px 12px} QPushButton:hover{background:#e8f2fb;border-color:#6f9fc8}
        QComboBox,QSpinBox,QDoubleSpinBox{background:white;border:1px solid #b9c7d5;border-radius:4px;padding:4px;min-height:22px}
        QDockWidget{font-weight:600;color:#17324a} QDockWidget::title{background:#e7f0f8;border-bottom:1px solid #c5d4e1;padding:7px;text-align:left}
        QTreeWidget,QTableWidget,QListWidget{background:white;alternate-background-color:#f7fafc;border:1px solid #cbd6df;gridline-color:#e1e7ed}
        QHeaderView::section{background:#eaf1f7;color:#20384d;border:0;border-right:1px solid #d2dce5;border-bottom:1px solid #c5d2dd;padding:6px;font-weight:600}
        QTableWidget::item:selected,QTreeWidget::item:selected{background:#cfe6f8;color:#102c43}
        QTabWidget::pane{border:1px solid #c9d5df;background:white} QTabBar::tab{background:#e8eef4;padding:7px 14px;border:1px solid #cbd5df} QTabBar::tab:selected{background:white;color:#0e568b;border-bottom-color:white}
        QGroupBox{font-weight:600;border:1px solid #ccd7e0;border-radius:5px;margin-top:12px;padding-top:10px;background:#fbfcfd} QGroupBox::title{subcontrol-origin:margin;left:10px;padding:0 4px}
        QStatusBar{background:#eef4f8;border-top:1px solid #cbd7e0;color:#31536d}
        ''')

    def _style_plot(self,p):
        p.getPlotItem().layout.setContentsMargins(10,20,10,10)
        p.setBackground('w'); p.showGrid(x=False,y=False); p.getPlotItem().getAxis('bottom').setPen('#111'); p.getPlotItem().getAxis('left').setPen('#111')
        p.getPlotItem().getAxis('bottom').setTextPen('#111'); p.getPlotItem().getAxis('left').setTextPen('#111')
        vb=p.getViewBox()
        # PyQtGraph's default wheel zoom is fairly aggressive (~25% per notch).
        # A much smaller factor gives chromatography-style fine control on both
        # the X and Y axes, including when the pointer is over an axis.
        try: vb.state['wheelScaleFactor']=-1.0/60.0
        except Exception: pass
        # Keep physical axes non-negative and prevent accidental microscopic ranges.
        vb.setLimits(xMin=0.0, yMin=0.0, minXRange=0.015, minYRange=1.0)

    def _plot_widget(self,title=None):
        # Scientific notation is mandatory on every intensity (Y) axis.
        axes={'left':ScientificAxisItem(orientation='left')}
        plot=pg.PlotWidget(title=title, axisItems=axes)
        plot.getPlotItem().titleLabel.setMinimumHeight(28)
        return plot


    def _default_feature_color(self,row,index):
        from .subtype_colors import default_subtype_color
        path=getattr(self,'_results_library',None) or self.current_library
        return default_subtype_color(row,path) or self._feature_color(index)

    @staticmethod
    def _feature_color(index):
        # Deterministic high-separation palette. Adjacent/overlapping features never
        # share a colour, even when the result set is larger than a short fixed palette.
        h=(0.618033988749895*int(index)+0.03)%1.0
        r,g,b=colorsys.hsv_to_rgb(h,0.78,0.86)
        return '#%02x%02x%02x'%(round(r*255),round(g*255),round(b*255))

    @staticmethod
    def _overlap_label_mask(df):
        """Annotation-only collision control with no transitive grouping.

        Every independent local peak is labelled.  A lower peak loses its label
        only when its apex and a taller already-labelled peak mutually fall inside
        each other's detected peak interval (or, when boundaries are unavailable,
        their apexes are within 0.18 min).  This deliberately avoids A-B/B-C chain
        merging, which previously hid labels from otherwise independent peaks.
        XIC visibility is never changed here.
        """
        if df is None or len(df)==0: return []
        rows=[]
        for pos,(_,r) in enumerate(df.iterrows()):
            rt=float(r.get('rt',0.0)); a=r.get('peak_start_rt',np.nan); b=r.get('peak_end_rt',np.nan)
            valid=np.isfinite(a) and np.isfinite(b) and float(b)>float(a)
            if valid: a,b=float(a),float(b)
            else: a,b=rt-0.18,rt+0.18
            height=float(r.get('height',0.0))
            rows.append({'pos':pos,'rt':rt,'a':a,'b':b,'h':height,'valid':valid})

        # Tallest first. Suppression is pairwise against a visible taller label;
        # suppressed peaks never suppress another peak, so overlap cannot propagate.
        mask=[False]*len(rows); visible=[]
        for q in sorted(rows,key=lambda z:z['h'],reverse=True):
            conflict=False
            for w in visible:
                if q['valid'] and w['valid']:
                    conflict=(w['a'] <= q['rt'] <= w['b'] and q['a'] <= w['rt'] <= q['b'])
                else:
                    conflict=abs(q['rt']-w['rt']) <= 0.18
                if conflict: break
            if not conflict:
                mask[q['pos']]=True; visible.append(q)
        return mask

    def _build(self):
        menu=self.menuBar(); filem=menu.addMenu(self._t('File','文件')); methodm=menu.addMenu(self._t('Method','方法')); viewm=menu.addMenu(self._t('View','视图')); libm=menu.addMenu(self._t('Library','糖库'))
        filem.addAction(self._t('Open MS data…','打开质谱文件…'),self._choose_mzml)
        filem.addAction(self._t('Import multiple files…','多文件导入…'),self._choose_multiple_inputs)
        filem.addAction(self._t('Export results…','导出结果…'),self._export_results_csv)
        filem.addAction(self._t('Export abundance…','导出丰度…'),self._export_abundance_csv)
        filem.addAction(self._t('Export merged results…','导出合并结果…'),self._export_results_csv)
        filem.addAction(self._t('Export merged abundance…','导出合并丰度…'),self._export_combined_abundance_csv)
        filem.addAction(self._t('Export glycan overview SVG…','导出糖型总览 SVG…'),self._export_overview_svg)
        viewm.addAction(self._t('MS1 Score Breakdown…','MS1 评分明细…'),self._show_ms1_score_breakdown)
        lang=viewm.addMenu(self._t('Language','语言'));lang.addAction('English',lambda:self._set_language('en'));lang.addAction('中文',lambda:self._set_language('zh'))

        builtins=libm.addMenu(self._t('Built-in Glycan Libraries','内置糖库'))
        for library_name in self._builtin_libraries():
            builtins.addAction(library_name,lambda checked=False,n=library_name:self._select_builtin_library(n))
        libm.addAction(self._t('Edit / Create Library…','编辑 / 新建糖库…'),self._edit_library);         libm.addAction(self._t('Import Custom Library…','导入自定义糖库…'),self._choose_library); libm.addAction(self._t('View Current Library…','查看当前糖库…'),self._show_library); libm.addSeparator(); libm.addAction(self._t('Use Built-in Default Library','使用内置默认糖库'),self._use_default_library)
        tb=self.addToolBar('Main'); self._main_toolbar=tb; tb.setMovable(False); tb.setIconSize(QtCore.QSize(18,18)); tb.setToolButtonStyle(QtCore.Qt.ToolButtonTextBesideIcon)
        self.open_action=tb.addAction(self.style().standardIcon(QtWidgets.QStyle.SP_DialogOpenButton),self._t('Open MS data','打开质谱数据'))
        display_action=tb.addAction(self.style().standardIcon(QtWidgets.QStyle.SP_FileDialogDetailedView),self._t('Display','显示')); display_action.triggered.connect(self._show_display_options)
        method_action=tb.addAction(self.style().standardIcon(QtWidgets.QStyle.SP_FileDialogContentsView),self._t('Method','方法')); method_action.triggered.connect(self._show_method_editor)
        tb.addSeparator(); tb.addWidget(QtWidgets.QLabel(self._t('Acquisition:','采集模式：'))); self.mode=QtWidgets.QComboBox(); self.mode.addItems(['DDA','DIA']); self.mode.setCurrentIndex(1 if self.method.get('ms2_mode','DDA')=='DIA' else 0); self.mode.currentIndexChanged.connect(self._ms2_mode_changed); self.mode.setMinimumWidth(90); tb.addWidget(self.mode)
        self.cancel_action=tb.addAction(self._t('Cancel','取消'));self.cancel_action.setEnabled(False);self.cancel_action.triggered.connect(lambda:self.jobs.cancel());self.run_action=tb.addAction(self.style().standardIcon(QtWidgets.QStyle.SP_MediaPlay),self._t('Run Analysis','运行分析')); tb.addSeparator(); self.library_status=QtWidgets.QLabel(self._t('Library: not loaded','当前糖库：未载入')); self.library_status.setStyleSheet('font-weight:600;color:#315f83;padding:0 8px'); tb.addWidget(self.library_status)
        self.chrom=self._plot_widget(title=self._t('Molecular Feature Chromatogram','分子特征色谱图')); self._style_plot(self.chrom); self.chrom.showGrid(x=True,y=True,alpha=.25); self.chrom.setLabel('bottom','Retention Time','min'); self.chrom.setLabel('left','Intensity'); self.setCentralWidget(self.chrom)
        self._dock_browser(); self._dock_table(); self._dock_method(); self._dock_spectrum(); self._dock_ms2(); self._dock_xic(); self.setDockOptions(QtWidgets.QMainWindow.AllowNestedDocks|QtWidgets.QMainWindow.AllowTabbedDocks|QtWidgets.QMainWindow.AnimatedDocks)

    def _dock_browser(self):
        d=QtWidgets.QDockWidget(self._t('Data Browser','数据浏览器'),self); d.setMinimumWidth(280); self.tree=QtWidgets.QTreeWidget(); self.tree.setHeaderHidden(True)
        root=QtWidgets.QTreeWidgetItem([self._t('Current Data','当前数据')]); root.setIcon(0,self.style().standardIcon(QtWidgets.QStyle.SP_DriveHDIcon))
        for x in ['TIC (MS1)','BPC (MS1)']: root.addChild(QtWidgets.QTreeWidgetItem([x]))
        self.xicroot=QtWidgets.QTreeWidgetItem([self._t('Extracted Ion Chromatograms (XIC)','提取离子色谱图 (XIC)')]); root.addChild(self.xicroot)
        spec=QtWidgets.QTreeWidgetItem([self._t('Spectra','谱图')]); spec.addChild(QtWidgets.QTreeWidgetItem(['MS1'])); spec.addChild(QtWidgets.QTreeWidgetItem(['MS2 (DDA/DIA)'])); root.addChild(spec)
        self.tree.addTopLevelItem(root); root.setExpanded(True); self.xicroot.setExpanded(True); spec.setExpanded(True); d.setWidget(self.tree); self.addDockWidget(QtCore.Qt.LeftDockWidgetArea,d)

    def _dock_table(self):
        d=QtWidgets.QDockWidget(self._t('Compound / Glycan List','化合物列表'),self); d.setMinimumWidth(570)
        wrap=QtWidgets.QWidget(); vl=QtWidgets.QVBoxLayout(wrap);vl.setContentsMargins(3,3,3,3)
        bar=QtWidgets.QHBoxLayout();bar.addWidget(QtWidgets.QLabel(self._t('Score','评分')))
        self.result_filter=QtWidgets.QComboBox();self.result_filter.addItems(['Accepted','Review','Ambiguous',self._t('All','全部')]);self.result_filter.setCurrentIndex(3);self.result_filter.hide()
        self.score_operator=QtWidgets.QComboBox();self.score_operator.addItems(['>','>=','<','<=','=']);self.score_operator.setCurrentText(self.method.get('score_operator','>'));self.score_operator.currentTextChanged.connect(self._score_operator_changed);bar.addWidget(self.score_operator)
        self.score_filter=QtWidgets.QDoubleSpinBox();self.score_filter.setRange(0,100);self.score_filter.setDecimals(2 if self.method.get('extraction_mode_type','Glycan')=='Glycan' else 4);self.score_filter.setValue(float(self.method.get('score_threshold',0.0)));self.score_filter.valueChanged.connect(self._score_filter_changed);bar.addWidget(self.score_filter)
        self.batch_color_btn=QtWidgets.QPushButton(self._t('Feature colors…','糖型颜色设置…'));self.batch_color_btn.clicked.connect(self._batch_edit_color);bar.addWidget(self.batch_color_btn);bar.addStretch(1);vl.addLayout(bar)
        filter_host=QtWidgets.QWidget();filter_layout=QtWidgets.QVBoxLayout(filter_host)
        self._add_list_filter_controls(filter_layout)
        filter_host.hide();self._hidden_filter_host=filter_host
        self.abundance_note.hide()
        self._column_filters={}
        self.page_label=QtWidgets.QLabel('0');self.page_label.hide()
        self.table=FeatureTableWidget(0,23); self.table.setAlternatingRowColors(True); self.table.setHorizontalHeaderLabels([self._t('Show','显示'),self._t('Color','颜色'),self._t('Glycan','糖型'),'RT (min)','m/z','z',self._t('Height','峰高'),self._t('Height abundance %','峰高丰度 %'),self._t('Volume','体积'),self._t('Volume abundance %','体积丰度 %'),self._t('Peak Area','峰面积'),self._t('Area abundance %','峰面积丰度 %'),self._t('RT Start','起始 RT'),self._t('RT End','结束 RT'),'Score',self._t('Isotope Distribution Score','同位素分布评分'),self._t('Status','状态'),self._t('Confidence','置信度'), 'MS2 √/×',self._t('Glycan diagnostic ion types','糖诊断离子种类'),self._t('NeuAc ions','NeuAc 诊断离子'),self._t('NeuGc ions','NeuGc 诊断离子'),self._t('Diagnostic ion matched peaks','特征离子匹配谱峰总数')]); self.table.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectRows); self.table.setSelectionMode(QtWidgets.QAbstractItemView.ExtendedSelection); self.table.itemSelectionChanged.connect(self._selected); self.table.cellClicked.connect(self._focus_clicked_row); self.table.cellDoubleClicked.connect(self._edit_color); self.table.itemChanged.connect(self._visibility_changed); vl.addWidget(self.table)
        self.table.horizontalHeader().setContextMenuPolicy(QtCore.Qt.CustomContextMenu)
        self.table.horizontalHeader().customContextMenuRequested.connect(self._open_column_filter)
        self.table.horizontalHeader().sectionClicked.connect(self._sort_results_column)
        self.table.horizontalHeader().setToolTip(self._t('Click to sort ascending/descending; right-click to filter values.','单击表头升序／降序排序；右键筛选实际值。'))
        self.table.setContextMenuPolicy(QtCore.Qt.CustomContextMenu);self.table.customContextMenuRequested.connect(self._result_context_menu)
        d.setWidget(wrap); self.addDockWidget(QtCore.Qt.RightDockWidgetArea,d)

    def _dock_method(self):
        d=QtWidgets.QDockWidget(self._t('Method Summary','方法摘要'),self); d.setMinimumWidth(280); w=QtWidgets.QWidget(); lay=QtWidgets.QVBoxLayout(w); title=QtWidgets.QLabel(self._t('MS1 Molecular Feature Method','MS1 分子特征方法')); title.setStyleSheet('font-size:11pt;font-weight:700;color:#234f70'); lay.addWidget(title); self.method_summary=QtWidgets.QLabel(); self.method_summary.setWordWrap(True); self.method_summary.setMinimumHeight(95); self.method_summary.setStyleSheet('background:white;border:1px solid #cbd8e2;border-radius:5px;padding:9px'); lay.addWidget(self.method_summary); self._refresh_method_summary(); btn=QtWidgets.QPushButton(self._t('Edit Method…','编辑方法…')); btn.clicked.connect(self._show_method_editor); lay.addWidget(btn); lay.addStretch(1); d.setWidget(w); self.addDockWidget(QtCore.Qt.LeftDockWidgetArea,d)

    def _dock_spectrum(self):
        d=QtWidgets.QDockWidget(self._t('Mass Spectrum','质谱图'),self); self.spec=self._plot_widget(); self._style_plot(self.spec); self.spec.setLabel('bottom','m/z'); self.spec.setLabel('left',self._t('Relative intensity','相对强度'),'%'); d.setWidget(self.spec); self.addDockWidget(QtCore.Qt.BottomDockWidgetArea,d); self.specdock=d

    def _dock_ms2(self):
        d=QtWidgets.QDockWidget(self._t('Glycan MS2 Evidence','糖特征 MS2 证据'),self)
        w=QtWidgets.QWidget(); lay=QtWidgets.QVBoxLayout(w); lay.setContentsMargins(3,3,3,3)
        controls=QtWidgets.QHBoxLayout()
        self.ms2_mode_label=QtWidgets.QLabel('DDA ±1 min / DIA ±10 s')
        self.ms2_mode_label.hide()
        self.ms2_load_btn=QtWidgets.QPushButton(self._t('Load MS2 and match all features','读取 MS2 并匹配全部特征'));self.ms2_load_btn.setToolTip(self._t('Read the source file once, evaluate all features, and cache matching scans. Changing the selected feature will only display cached results.','一次读取源文件并匹配全部特征、缓存扫描结果；切换选中峰只显示缓存，不会重新运行 MS2 匹配。'))
        self.ms2_load_btn.clicked.connect(self._load_ms2_from_source)
        self.ms2_load_btn.hide()
        self.ms2_scan_select=QtWidgets.QComboBox();self.ms2_scan_select.setMinimumWidth(200)
        self.ms2_scan_select.currentIndexChanged.connect(self._show_selected_ms2)
        controls.addWidget(self.ms2_scan_select,1)
        lay.addLayout(controls)
        self.ms1_compare_plot=self._plot_widget();self._style_plot(self.ms1_compare_plot)
        self.ms1_compare_plot.setLabel('bottom','m/z');self.ms1_compare_plot.setLabel('left',self._t('MS1 intensity','MS1 强度'))
        self.ms1_compare_plot.setMinimumHeight(135);lay.addWidget(self.ms1_compare_plot,3)
        self.ms2_plot=self._plot_widget();self._style_plot(self.ms2_plot)
        self.ms2_plot.setLabel('bottom','m/z');self.ms2_plot.setLabel('left',self._t('Relative Abundance','相对丰度'),'%')
        self.ms2_plot.setMinimumHeight(300);lay.addWidget(self.ms2_plot,3); self._add_ms2_display_controls(lay)
        self.ms2_evidence=QtWidgets.QPlainTextEdit();self.ms2_evidence.setReadOnly(True);self.ms2_evidence.setMinimumHeight(45);self.ms2_evidence.setMaximumHeight(75)
        self.ms2_evidence.setPlainText(self._t('Select a glycan feature and load MS2 to inspect DDA precursor/isolation or DIA windows and oxonium ions.','选择糖型特征并读取 MS2，以检查 DDA 前体离子或 DIA 窗口和糖诊断离子。'))
        lay.addWidget(self.ms2_evidence,1)
        d.setWidget(w);self.addDockWidget(QtCore.Qt.BottomDockWidgetArea,d);self.ms2dock=d; QtCore.QTimer.singleShot(0,lambda:None if hasattr(self,'_three_columns') else self.resizeDocks([self.specdock,self.ms2dock,self.xicdock],[320,320,320],QtCore.Qt.Vertical))

    def _autoload_ms2_once(self):
        if not self.current_mzml or not hasattr(self,'all_df') or self.all_df.empty:return
        if self.ms2_loaded_path==str(self.current_mzml) and self._ms2_cache_ready:return
        self._load_ms2_from_source()

    def _ms2_mode_changed(self, idx):
        self.method['ms2_mode']='DIA' if idx==1 else 'DDA'
        # Re-match all features once when the acquisition mode changes; selection
        # changes below only read the cache and never rerun matching.
        self._ms2_cache_ready=False
        if self.ms2_scans is not None and hasattr(self,'all_df'):
            self._cache_ms2_statuses();self._refresh_result_view()
        if hasattr(self,'ms2_scan_select'):self._update_ms2_for_feature()
        self._refresh_method_summary()

    def _load_ms2_from_source(self):
        if not self.current_mzml:
            QtWidgets.QMessageBox.information(self,'MS2',self._t('Please open source mzML first.','请先打开源 mzML 文件。'));return
        from glycanextract.core.ms2 import read_ms2
        source=Path(self.current_mzml)
        dlg=QtWidgets.QProgressDialog(self._t('Loading MS2 scans...','正在读取 MS2 扫描...'),None,0,0,self)
        dlg.setWindowModality(QtCore.Qt.ApplicationModal);dlg.show();QtWidgets.QApplication.processEvents()
        try:
            from glycanextract.core.input_formats import validate_mzml_path
            source=validate_mzml_path(source)
            self.ms2_scans=read_ms2(source)
            self._ms2_cache_ready=False
            self._cache_ms2_statuses()
            self.ms2_loaded_path=str(self.current_mzml)
            self._refresh_result_view()
            self._update_ms2_for_feature()
            matched_features=int((self.all_df['ms2_matched_scans'].fillna(0).astype(int)>0).sum()) if hasattr(self,'all_df') and 'ms2_matched_scans' in self.all_df else 0
            self.statusBar().showMessage(f'MS2 spectra loaded: {len(self.ms2_scans)}; feature matches cached: {matched_features}; MS1 Volume unchanged')
        except Exception as exc:
            QtWidgets.QMessageBox.critical(self,self._t('MS2 read error','MS2 读取错误'),str(exc))
        finally:dlg.close()

    def _update_ms2_for_feature(self):
        if not hasattr(self,'ms2_scan_select'):return
        self.ms2_scan_select.blockSignals(True);self.ms2_scan_select.clear()
        self._ms2_annotations=[];self._ms2_display_mz=np.array([]);self._ms2_display_y=np.array([]);self.ms2_peak_table.setRowCount(0);self.ms2_plot.clear();self.ms2_plot.setTitle('');self.ms2_evidence.clear();self._style_plot(self.ms2_plot)
        self._draw_ms1_comparison();self._ms2_matches=[]
        if self.ms2_scans is None:
            self.ms2_evidence.setPlainText(self._t('MS2 not loaded; press Load MS2.','尚未读取 MS2；请点击读取 MS2。'))
        elif not hasattr(self,'table') or not self.table.selectionModel().selectedRows() or self.df.empty:
            self.ms2_evidence.setPlainText(self._t('Select a feature for MS2 matching.','请选择一个特征峰进行 MS2 匹配。'))
        else:
            i=self.table.selectionModel().selectedRows()[0].row()
            if i>=len(self.df):
                self.ms2_scan_select.blockSignals(False);return
            row=self.df.iloc[i]
            # Matching and fragment extraction happen once for the whole result
            # set after source MS2 is loaded. Row changes only access this cache.
            if not getattr(self,'_ms2_cache_ready',False):
                self._cache_ms2_statuses()
            self._ms2_matches=list(self._ms2_display_cache.get(self._row_key(row),[]))
            selected_rt=self._feature_display_rt(row)
            selected_mz=float(row.get('theoretical_mz',row.observed_mz)) if row.get('instrument_mode')=='RNA' else float(row.observed_mz)
            for item in self._ms2_matches:
                item['feature_code']=str(row.code);item['feature_rt']=selected_rt;item['feature_charge']=int(row.charge);item['feature_mz']=selected_mz
                scan=item['scan']
                text=f"RT {scan.rt:.3f} | {self._t('precursor','前体离子')} {scan.precursor_mz if scan.precursor_mz is not None else 'N/A'}"
                if self.method.get('ms2_mode','DDA')=='DIA':
                    win=f'{scan.isolation_lower:.3f}-{scan.isolation_upper:.3f}' if scan.isolation_lower is not None and scan.isolation_upper is not None else self._t('not reported','未报告')
                    text+=f" | {self._t('isolation window','隔离窗口')} {win}"
                text+=f" | {self._t('diagnostic ions','诊断离子')} {len(item.get('fragments',[]))}"
                self.ms2_scan_select.addItem(text)
            if not self._ms2_matches:
                window=f'±{self.method.get("dda_ms2_window_min",1)} min' if self.method.get('ms2_mode','DDA')=='DDA' else f'±{self.method.get("dia_ms2_window_sec",10)} s'
                self.ms2_evidence.setPlainText(f'No matching MS2 for Feature {int(row.feature_id)} ({row.code}), precursor {selected_mz:.5f}, RT {selected_rt:.3f} ({self.method.get("ms2_mode","DDA")}, {window}).')
        self.ms2_scan_select.setEnabled(bool(self._ms2_matches))
        self.ms2_scan_select.blockSignals(False)
        if self._ms2_matches:self._show_selected_ms2(0)

    def _show_selected_ms2(self, idx):
        if idx<0 or idx>=len(getattr(self,'_ms2_matches',[])):
            self.ms2_plot.clear();self.ms2_plot.setTitle('');self.ms2_peak_table.setRowCount(0);self.ms2_evidence.clear();self._ms2_annotations=[];self._ms2_display_mz=np.array([]);self._ms2_display_y=np.array([]);return
        item=self._ms2_matches[idx]
        rows=self.table.selectionModel().selectedRows()
        if not rows:return
        selected=self.df.iloc[rows[0].row()]
        if (str(selected.code),int(selected.charge),float(self._feature_display_rt(selected)))!=(item['feature_code'],item['feature_charge'],item['feature_rt']):
            self.ms2_plot.clear();self.ms2_plot.setTitle('');self.ms2_peak_table.setRowCount(0);self.ms2_evidence.clear();return
        s=item['scan'];self._render_ms2_spectrum(item)
        precursor=f'{s.precursor_mz:.5f}' if s.precursor_mz is not None else self._t('not reported','未报告')
        note=''
        if selected.get('instrument_mode') not in ('RNA','Glyco-nucleoside'):
            from glycanextract.core.diagnostics import library_sialic_compositions,ion_family
            library=getattr(self,'_results_library',None) or self.current_library
            if library:
                key=str(library)
                if getattr(self,'_sialic_evidence_library',None)!=key:
                    self._sialic_evidence_compositions=library_sialic_compositions(key)
                    self._sialic_evidence_library=key
                counts=self._sialic_evidence_compositions.get(str(selected.code).replace('_',''))
                observed={ion_family(f['name']) for f in item.get('fragments',[])}
                missing=[]
                if counts is not None:
                    if counts[0] and 'NeuAc' not in observed:missing.append('NeuAc')
                    if counts[1] and 'NeuGc' not in observed:missing.append('NeuGc')
                if missing:
                    note=self._t('No '+ '/'.join(missing)+'-specific ion; composition unconfirmed',
                                 '无 '+ '/'.join(missing)+' 特异离子；糖组成未证实')
                elif item.get('fragments') and not observed.intersection({'NeuAc','NeuGc'}):
                    note=self._t('Generic glycan fragments; composition unconfirmed','仅通用糖碎片；糖组成未证实')
        if note:
            title=f"{item['feature_code']} | {note} | z={item['feature_charge']} | MS2 RT {s.rt:.4f} min | precursor {precursor}"
        else:
            title=f"{item['feature_code']} | selected z={item['feature_charge']} | peak RT {item['feature_rt']:.4f} min | MS2 RT {s.rt:.4f} min | precursor {precursor}"
        self.ms2_plot.setTitle(title)

    def _dock_xic(self):
        d=QtWidgets.QDockWidget(self._t('Extracted Ion Chromatogram (XIC)','提取离子色谱图 (XIC)'),self); self.xic=self._plot_widget(); self._style_plot(self.xic); self.xic.setLabel('bottom','Retention Time','min'); self.xic.setLabel('left','Intensity'); d.setWidget(self.xic); self.addDockWidget(QtCore.Qt.BottomDockWidgetArea,d); self.xicdock=d

    def _show_method_editor(self):
        dlg=QtWidgets.QDialog(self); dlg.setWindowTitle(self._t('Molecular Feature Method Editor','分子特征方法编辑器')); dlg.resize(820,650)
        root=QtWidgets.QVBoxLayout(dlg); tabs=QtWidgets.QTabWidget(); root.addWidget(tabs)

        page=QtWidgets.QWidget(); form=QtWidgets.QFormLayout(page)
        fullrt=QtWidgets.QCheckBox(self._t('Full RT range','全部保留时间'));fullrt.setChecked(bool(self.method.get('full_rt',True)));form.addRow('',fullrt)
        rtbox=QtWidgets.QWidget(); rth=QtWidgets.QHBoxLayout(rtbox); rth.setContentsMargins(0,0,0,0)
        rtmin=QtWidgets.QDoubleSpinBox(); rtmin.setRange(0,10000); rtmin.setDecimals(3); rtmin.setValue(float(self.method.get('rt_min',0.0))); rtmin.setSuffix(' min')
        rtmax=QtWidgets.QDoubleSpinBox(); rtmax.setRange(0,10000); rtmax.setDecimals(3); rtmax.setValue(float(self.method.get('rt_max',60.0))); rtmax.setSuffix(' min'); rth.addWidget(rtmin); rth.addWidget(QtWidgets.QLabel('–')); rth.addWidget(rtmax); form.addRow(self._t('Retention time range','保留时间范围'),rtbox)
        fullmz=QtWidgets.QCheckBox(self._t('Full m/z range','全部 m/z 范围'));fullmz.setChecked(bool(self.method.get('full_mz',True)));form.addRow('',fullmz)
        mzbox=QtWidgets.QWidget(); mzh=QtWidgets.QHBoxLayout(mzbox); mzh.setContentsMargins(0,0,0,0)
        mzmin=QtWidgets.QDoubleSpinBox(); mzmin.setRange(0,100000); mzmin.setDecimals(4); mzmin.setValue(float(self.method.get('mz_min',100.0)))
        mzmax=QtWidgets.QDoubleSpinBox(); mzmax.setRange(0,100000); mzmax.setDecimals(4); mzmax.setValue(float(self.method.get('mz_max',3000.0))); mzh.addWidget(mzmin); mzh.addWidget(QtWidgets.QLabel('–')); mzh.addWidget(mzmax); form.addRow('m/z '+self._t('range','范围'),mzbox)
        rtbox.setEnabled(not fullrt.isChecked());mzbox.setEnabled(not fullmz.isChecked());fullrt.toggled.connect(lambda on:rtbox.setEnabled(not on));fullmz.toggled.connect(lambda on:mzbox.setEnabled(not on))
        maxz=QtWidgets.QSpinBox(); maxz.setRange(1,3); maxz.setValue(int(self.method.get('max_charge',3))); form.addRow(self._t('Maximum charge state','最大电荷态'),maxz)
        ppm=QtWidgets.QDoubleSpinBox(); ppm.setRange(0.1,50 if self.method.get('extraction_mode_type')=='RNA' else 100); ppm.setDecimals(2); ppm.setValue(float(self.method.get('ppm',10.0))); ppm.setSuffix(' ppm'); form.addRow(self._t('Extraction m/z tolerance','提取 m/z 容差'),ppm)
        spbox=QtWidgets.QWidget(); sph=QtWidgets.QHBoxLayout(spbox); sph.setContentsMargins(0,0,0,0)
        spmz=QtWidgets.QDoubleSpinBox(); spmz.setRange(0,1); spmz.setDecimals(5); spmz.setValue(float(self.method.get('spacing_tolerance_mz',0.0015))); spmz.setSuffix(' m/z')
        spppm=QtWidgets.QDoubleSpinBox(); spppm.setRange(0,100); spppm.setDecimals(2); spppm.setValue(float(self.method.get('spacing_tolerance_ppm',15.0))); spppm.setSuffix(' ppm'); sph.addWidget(spmz); sph.addWidget(spppm); form.addRow(self._t('Peak spacing tolerance','峰间距容差'),spbox)
        maxiso=QtWidgets.QSpinBox(); maxiso.setRange(2,32); maxiso.setValue(int(self.method.get('max_isotope',8))); form.addRow(self._t('Maximum isotope index (M+k)','最高同位素阶数（M+k）'),maxiso)
        msppm=QtWidgets.QDoubleSpinBox(); msppm.setRange(0.1,50 if self.method.get('extraction_mode_type')=='RNA' else 100); msppm.setDecimals(2); msppm.setValue(float(self.method.get('ms1_mass_error_ppm',10.0))); msppm.setSuffix(' ppm'); form.addRow(self._t('MS1 mass error','一级质谱质量偏差'),msppm)
        tabs.addTab(page,self._t('Extraction','提取'))

        filt=QtWidgets.QWidget(); ff=QtWidgets.QFormLayout(filt)
        absrow=QtWidgets.QWidget(); ah=QtWidgets.QHBoxLayout(absrow); ah.setContentsMargins(0,0,0,0); absen=QtWidgets.QCheckBox(self._t('Enable','启用')); absen.setChecked(bool(self.method.get('abs_height_enabled',False))); absval=QtWidgets.QDoubleSpinBox(); absval.setRange(0,1e12); absval.setDecimals(0); absval.setValue(float(self.method.get('min_height',0.0))); ah.addWidget(absen); ah.addWidget(QtWidgets.QLabel('≥')); ah.addWidget(absval); ff.addRow(self._t('Absolute peak height','绝对峰高'),absrow)
        relrow=QtWidgets.QWidget(); rh=QtWidgets.QHBoxLayout(relrow); rh.setContentsMargins(0,0,0,0); relen=QtWidgets.QCheckBox(self._t('Enable','启用')); relen.setChecked(bool(self.method.get('rel_height_enabled',False))); relval=QtWidgets.QDoubleSpinBox(); relval.setRange(0,100); relval.setDecimals(2); relval.setValue(float(self.method.get('relative_height_pct',0.0))); relval.setSuffix(' %'); rh.addWidget(relen); rh.addWidget(QtWidgets.QLabel('≥')); rh.addWidget(relval); ff.addRow(self._t('Relative peak height','相对峰高'),relrow)
        score=QtWidgets.QDoubleSpinBox(); score.setRange(0,100); score.setDecimals(2 if self.method.get('extraction_mode_type','Glycan')=='Glycan' else 4); score.setValue(float(self.method.get('score_threshold',0.0))); score.setSuffix(' / 100'); scorebox=QtWidgets.QWidget(); scorelayout=QtWidgets.QHBoxLayout(scorebox); scorelayout.setContentsMargins(0,0,0,0); scoreop=QtWidgets.QComboBox(); scoreop.addItems(['>','>=','<','<=','=']); scoreop.setCurrentText(self.method.get('score_operator','>')); scorelayout.addWidget(scoreop); scorelayout.addWidget(score); ff.addRow(self._t('Custom score threshold','自定义分数阈值'),scorebox)
        tabs.addTab(filt,self._t('Peak Filters','峰高过滤器'))
        iotab=QtWidgets.QWidget();ioform=QtWidgets.QFormLayout(iotab)
        vendor=QtWidgets.QComboBox();[vendor.addItem(self._t('Auto','自动') if x=='Auto' else self._t('Generic mzML','通用 mzML') if x=='Generic mzML' else x,x) for x in ['Auto','Agilent','SCIEX','Thermo','Waters','Bruker','Shimadzu','Generic mzML']];vendor.setCurrentIndex(max(0,vendor.findData(self.method.get('instrument_vendor','Auto'))));ioform.addRow(self._t('Source instrument','来源仪器'),vendor)
        extraction_type=QtWidgets.QComboBox();extraction_type.addItem(self._t('Glycan','糖型'),'Glycan');extraction_type.addItem('RNA','RNA');extraction_type.addItem('Glyco-nucleoside','Glyco-nucleoside');extraction_type.setCurrentIndex(max(0,extraction_type.findData(self.method.get('extraction_mode_type','Glycan'))));ioform.addRow(self._t('Extraction mode','提取模式'),extraction_type)
        rna_min=QtWidgets.QSpinBox();rna_min.setRange(1,1);rna_min.setValue(1);ioform.addRow(self._t('RNA minimum charge','RNA 最小电荷态'),rna_min)
        rna_max=QtWidgets.QSpinBox();rna_max.setRange(1,1);rna_max.setValue(1);ioform.addRow(self._t('RNA maximum charge','RNA 最大电荷态'),rna_max)
        rna_pol=QtWidgets.QComboBox();rna_pol.addItem(self._t('negative','负离子'),'negative');rna_pol.addItem(self._t('positive','正离子'),'positive');rna_pol.setCurrentIndex(max(0,rna_pol.findData(self.method.get('rna_polarity','negative'))));ioform.addRow(self._t('RNA polarity','RNA 极性'),rna_pol)
        ioform.addRow(QtWidgets.QLabel(self._t('RNA uses the same Glycan MS1 extraction, isotope scoring and Volume; MS2 matches RNA Product m/z (positive ions, charges 1–3).','RNA 模式共用糖链 MS1 找峰、同位素评分和 Volume；MS2 匹配 RNA Product m/z（正离子，电荷 1–3）。')))
        tabs.addTab(iotab,self._t('Input / RNA','输入 / RNA'))
        ms2tab=QtWidgets.QWidget();ms2form=QtWidgets.QFormLayout(ms2tab)
        ms2type=QtWidgets.QComboBox();ms2type.addItems(['DDA','DIA']);ms2type.setCurrentText(self.method.get('ms2_mode','DDA'));ms2form.addRow(self._t('Acquisition','采集模式'),ms2type)
        dda_window=QtWidgets.QDoubleSpinBox();dda_window.setRange(.01,10);dda_window.setDecimals(2);dda_window.setValue(float(self.method.get('dda_ms2_window_min',1.)));dda_window.setSuffix(' min');ms2form.addRow(self._t('DDA apex ±','DDA 峰顶时间窗口 ±'),dda_window)
        dia_window=QtWidgets.QDoubleSpinBox();dia_window.setRange(1,120);dia_window.setDecimals(1);dia_window.setValue(float(self.method.get('dia_ms2_window_sec',10.)));dia_window.setSuffix(' s');ms2form.addRow(self._t('DIA apex ±','DIA 峰顶时间窗口 ±'),dia_window)
        precursor_ppm=QtWidgets.QDoubleSpinBox();precursor_ppm.setRange(1,50 if self.method.get('extraction_mode_type')=='RNA' else 200);precursor_ppm.setValue(float(self.method.get('ms2_precursor_ppm',20)));precursor_ppm.setSuffix(' ppm');ms2form.addRow(self._t('DDA precursor match','DDA 前体离子匹配容差'),precursor_ppm)
        frag_ppm=QtWidgets.QDoubleSpinBox();frag_ppm.setRange(1,50 if self.method.get('extraction_mode_type')=='RNA' else 200);frag_ppm.setValue(float(self.method.get('ms2_fragment_ppm',20)));frag_ppm.setSuffix(' ppm');ms2form.addRow(self._t('Diagnostic fragment tolerance','诊断碎片离子容差'),frag_ppm)
        relfrag=QtWidgets.QDoubleSpinBox();relfrag.setRange(.1,.1);relfrag.setDecimals(2);relfrag.setValue(float(self.method.get('ms2_min_relative_intensity_pct',.1)));relfrag.setSuffix(' %');ms2form.addRow(self._t('Minimum relative MS2 intensity','MS2 最低相对强度'),relfrag)
        mode_thresholds={self.method.get('extraction_mode_type','Glycan'):relfrag.value()}
        previous_mode=[self.method.get('extraction_mode_type','Glycan')]
        def change_relative_mode(_):
            mode_thresholds[previous_mode[0]]=relfrag.value()
            target=extraction_type.currentData()
            for control,original_max in ((ppm,100),(msppm,100),(frag_ppm,200),(precursor_ppm,200)):
                control.setMaximum(50 if target=='RNA' else original_max)
            relfrag.setMinimum(.1 if target=='RNA' else 0.)
            relfrag.setValue(mode_thresholds.get(target,.1 if target=='RNA' else 1.))
            previous_mode[0]=target
        extraction_type.currentIndexChanged.connect(change_relative_mode)
        extraction_type.currentIndexChanged.connect(lambda index: score.setDecimals(2 if extraction_type.currentData()=='Glycan' else 4))
        ms2form.addRow(QtWidgets.QLabel(self._t('MS2 evidence does not alter v1.05 MS1 detection or Volume.','MS2 证据不改变 v1.05 的 MS1 检测结果或体积。')))
        tabs.addTab(ms2tab,'MS2 (DDA/DIA)')

        ecc=QtWidgets.QWidget(); ef=QtWidgets.QFormLayout(ecc); eccen=QtWidgets.QCheckBox(self._t('Extract ECC after feature detection','检测 feature 后提取 ECC')); eccen.setChecked(bool(self.method.get('extract_ecc',True))); ef.addRow(self._t('ECC extraction','ECC 提取'),eccen)
        note=QtWidgets.QLabel(self._t('ECC uses the retained feature m/z, charge/isotope evidence and the selected RT/m/z method range. It is displayed in the central chromatogram and selected-feature XIC panels.','ECC 使用保留 feature 的 m/z、电荷/同位素证据以及当前方法的 RT/m/z 范围，并显示在中央色谱图和所选 feature 的 XIC 面板。')); note.setWordWrap(True); ef.addRow('',note); tabs.addTab(ecc,'ECC')

        bb=QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.Ok|QtWidgets.QDialogButtonBox.Cancel); bb.button(QtWidgets.QDialogButtonBox.Ok).setText(self._t('OK','确定')); bb.button(QtWidgets.QDialogButtonBox.Cancel).setText(self._t('Cancel','取消')); bb.accepted.connect(dlg.accept); bb.rejected.connect(dlg.reject); root.addWidget(bb)
        if dlg.exec()==QtWidgets.QDialog.Accepted:
            if (not fullrt.isChecked() and rtmax.value()<=rtmin.value()) or (not fullmz.isChecked() and mzmax.value()<=mzmin.value()): QtWidgets.QMessageBox.warning(self,self._t('Method','方法'),self._t('The upper RT/m/z bound must be greater than the lower bound.','RT/m/z 上限必须大于下限。')); return
            self.method.update({'full_rt':fullrt.isChecked(),'full_mz':fullmz.isChecked(),'ion':'+H','max_charge':int(maxz.value()),'max_isotope':int(maxiso.value()),'charges':list(range(1,int(maxz.value())+1)),'ppm':float(ppm.value()),'rt_min':float(rtmin.value()),'rt_max':float(rtmax.value()),'mz_min':float(mzmin.value()),'mz_max':float(mzmax.value()),'spacing_tolerance_mz':float(spmz.value()),'spacing_tolerance_ppm':float(spppm.value()),'ms1_mass_error_ppm':float(msppm.value()),'abs_height_enabled':absen.isChecked(),'min_height':float(absval.value()),'rel_height_enabled':relen.isChecked(),'relative_height_pct':float(relval.value()),'score_threshold':float(score.value()),'score_operator':scoreop.currentText(),'extract_ecc':eccen.isChecked(),'high_threshold':80.0,'ms2_mode':ms2type.currentText(),'dda_ms2_window_min':dda_window.value(),'dia_ms2_window_sec':dia_window.value(),'ms2_precursor_ppm':precursor_ppm.value(),'ms2_fragment_ppm':frag_ppm.value(),'ms2_min_relative_intensity_pct':relfrag.value(),'instrument_vendor':vendor.currentData(),'extraction_mode_type':extraction_type.currentData(),'rna_charge_min':rna_min.value(),'rna_charge_max':rna_max.value(),'rna_polarity':rna_pol.currentData()})
            self.mode.setCurrentIndex(0 if ms2type.currentText()=='DDA' else 1)
            if self.ms2_scans is not None and hasattr(self,'all_df'):self._cache_ms2_statuses()
            self._refresh_method_summary(); self._sync_score_filter_widget(); self._refresh_result_view()

    def _show_display_options(self):
        dlg=QtWidgets.QDialog(self); dlg.setWindowTitle(self._t('Chromatogram Display Options','色谱图显示选项')); dlg.resize(620,440); root=QtWidgets.QVBoxLayout(dlg); tabs=QtWidgets.QTabWidget(); root.addWidget(tabs); page=QtWidgets.QWidget(); form=QtWidgets.QFormLayout(page)
        dec=QtWidgets.QSpinBox(); dec.setRange(0,6); dec.setValue(int(self.display_options['decimals'])); form.addRow(self._t('Retention-time decimals','保留时间小数位'),dec); width=QtWidgets.QDoubleSpinBox(); width.setRange(.5,5); width.setValue(float(self.display_options['line_width'])); form.addRow(self._t('Trace line width','色谱线宽'),width); fill=QtWidgets.QCheckBox(self._t('Fill chromatographic peaks','峰填充')); fill.setChecked(bool(self.display_options['fill'])); form.addRow(self._t('Integration display','积分结果'),fill); alpha=QtWidgets.QSlider(QtCore.Qt.Horizontal); alpha.setRange(0,160); alpha.setValue(int(self.display_options['fill_alpha'])); form.addRow(self._t('Fill opacity','填充透明度'),alpha); labels=QtWidgets.QCheckBox(self._t('Show compound labels','显示化合物标签')); labels.setChecked(bool(self.display_options['labels'])); form.addRow(self._t('Peak labels','峰标签'),labels); vert=QtWidgets.QCheckBox(self._t('Vertical labels','垂直标签')); vert.setChecked(bool(self.display_options['vertical_labels'])); form.addRow('',vert); tabs.addTab(page,self._t('General','常规'))
        bb=QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.Ok|QtWidgets.QDialogButtonBox.Cancel); bb.button(QtWidgets.QDialogButtonBox.Ok).setText(self._t('OK','确定')); bb.button(QtWidgets.QDialogButtonBox.Cancel).setText(self._t('Cancel','取消')); bb.accepted.connect(dlg.accept); bb.rejected.connect(dlg.reject); root.addWidget(bb)
        if dlg.exec()==QtWidgets.QDialog.Accepted: self.display_options.update({'decimals':dec.value(),'line_width':width.value(),'fill':fill.isChecked(),'fill_alpha':alpha.value(),'labels':labels.isChecked(),'vertical_labels':vert.isChecked()}); self._refresh_result_view()

    def _refresh_method_summary(self):
        self._sync_inline_settings()
        if hasattr(self,'method_summary'):
            rt=self._t('Full RT','全部 RT') if self.method.get('full_rt',True) else f"RT {self.method['rt_min']:.3f}–{self.method['rt_max']:.3f} min"
            mz=self._t('Full m/z','全部 m/z') if self.method.get('full_mz',True) else f"m/z {self.method['mz_min']:.4f}–{self.method['mz_max']:.4f}"
            self.method_summary.setText(f"+H | {rt} | {mz} | z=1–{self.method.get('max_charge',3)} | MS1 ±{self.method.get('ms1_mass_error_ppm',10):.2f} ppm | Score {self.method.get('score_operator','>')} {self.method.get('score_threshold',0):g}")

    def _save_method(self):
        path,_=QtWidgets.QFileDialog.getSaveFileName(self,self._t('Save GlycoRNA-EX method','保存 GlycoRNA-EX 方法'),'GlycoRNA-EX_method.json','JSON (*.json)')
        if path:
            Path=__import__('pathlib').Path; Path(path).write_text(json.dumps(self.method,ensure_ascii=False,indent=2),encoding='utf-8')

    def _load_method(self):
        path,_=QtWidgets.QFileDialog.getOpenFileName(self,self._t('Load GlycoRNA-EX method','载入 GlycoRNA-EX 方法'),'','JSON (*.json)')
        if not path:return
        Path=__import__('pathlib').Path; d=json.loads(Path(path).read_text(encoding='utf-8'))
        # Ion chemistry is intentionally locked by the validated workflow.
        d['ion']='+H'; self.method.update(d); self.method['ion']='+H'; self.method['charges']=[int(z) for z in self.method.get('charges',[1,2,3]) if int(z) in (1,2,3)] or [1,2,3]; self.method['max_charge']=max(self.method['charges']); self.mode.setCurrentIndex(0 if self.method.get('ms2_mode','DDA')=='DDA' else 1); self._refresh_method_summary(); self._sync_score_filter_widget(); self.statusBar().showMessage(self._t('Method loaded: ','方法已载入：')+f"+H, charges {self.method['charges']}, {self.method['ppm']} ppm"); self._refresh_result_view()

    def _save_project(self):
        if not hasattr(self,'all_df') or self.all_df.empty:
            QtWidgets.QMessageBox.information(self,self._t('Save project','保存项目'),self._t('Run analysis before saving a project.','当前没有分析结果。请先运行分析。')); return
        default=(Path(self.current_mzml).stem if self.current_mzml else 'GlycoRNA-EX')+'_analysis.gexproj'
        path,_=QtWidgets.QFileDialog.getSaveFileName(self,self._t('Save GlycoRNA-EX analysis project','保存 GlycoRNA-EX 分析项目'),default,'GlycoRNA-EX Project (*.gexproj)')
        if not path:return
        if not path.lower().endswith('.gexproj'): path += '.gexproj'
        meta={'format':'GlycanExtractProject','version':2,'source_mzml':self.current_mzml,'method':self.method,'result_file':'results.csv','xic_file':'xic.npz' if self.cache is not None else None,'library_file':'library.csv','library_name':self.library_name,'library_source':self.library_source,'library_count':self.library_count,'display_options':self.display_options,'list_rules':self.list_rules,'list_search':self.list_search.text(),'status_filter':self.result_filter.currentIndex(),'color_overrides':self.color_overrides}
        with tempfile.TemporaryDirectory() as td:
            td=Path(td); self.all_df.to_csv(td/'results.csv',index=False,encoding='utf-8-sig')
            if self.cache is not None:
                payload={k:self.cache[k] for k in self.cache.files}; np.savez_compressed(td/'xic.npz',**payload)
            if self.current_library and Path(self.current_library).exists(): shutil.copy2(self.current_library,td/'library.csv')
            (td/'project.json').write_text(json.dumps(meta,ensure_ascii=False,indent=2),encoding='utf-8')
            with zipfile.ZipFile(path,'w',zipfile.ZIP_DEFLATED) as z:
                for name in ['project.json','results.csv','xic.npz','library.csv']:
                    f=td/name
                    if f.exists(): z.write(f,arcname=name)
        self.statusBar().showMessage(self._t('Analysis project saved: ','分析项目已保存：')+path)

    def _open_project(self):
        path,_=QtWidgets.QFileDialog.getOpenFileName(self,self._t('Open GlycoRNA-EX analysis project','打开 GlycoRNA-EX 分析项目'),'','GlycoRNA-EX Project (*.gexproj)')
        if not path:return
        try:
            project_dir=Path(tempfile.gettempdir())/'glycanextract_open_project'
            if project_dir.exists(): shutil.rmtree(project_dir)
            project_dir.mkdir(parents=True,exist_ok=True)
            with zipfile.ZipFile(path,'r') as z:
                names=set(z.namelist())
                if not {'project.json','results.csv'}.issubset(names): raise ValueError(self._t('Not a valid GlycoRNA-EX project file.','不是有效的 GlycoRNA-EX 项目文件。'))
                z.extract('project.json',project_dir); z.extract('results.csv',project_dir)
                if 'xic.npz' in names: z.extract('xic.npz',project_dir)
                if 'library.csv' in names: z.extract('library.csv',project_dir)
            meta=json.loads((project_dir/'project.json').read_text(encoding='utf-8'))
            if meta.get('format')!='GlycanExtractProject': raise ValueError(self._t('Unrecognized project format.','项目格式无法识别。'))
            method=dict(meta.get('method') or {}); method['ion']='+H'; self.method.update(method); self.method['ion']='+H'; self.method['charges']=[int(z) for z in self.method.get('charges',[1,2,3]) if int(z) in (1,2,3)] or [1,2,3]; self.method['max_charge']=max(self.method['charges']); self.mode.setCurrentIndex(0 if self.method.get('ms2_mode','DDA')=='DDA' else 1); self.display_options.update(meta.get('display_options',{})); self.color_overrides={int(k):v for k,v in meta.get('color_overrides',{}).items()}; self._refresh_method_summary(); self._sync_score_filter_widget()
            self.current_mzml=meta.get('source_mzml') or None; self.ms2_scans=None; self.ms2_loaded_path=None;self.ms2_status_by_key={}
            libsnap=project_dir/'library.csv'
            if libsnap.exists():
                self._set_library(libsnap,'project',silent=True)
                self._results_library=str(libsnap)
            self.list_rules=[tuple(rule) for rule in meta.get('list_rules',[])];self.list_search.blockSignals(True);self.list_search.setText(meta.get('list_search',''));self.list_search.blockSignals(False);self.result_filter.blockSignals(True);self.result_filter.setCurrentIndex(int(meta.get('status_filter',3)));self.result_filter.blockSignals(False)
            cache=project_dir/'xic.npz'; self.load_results(project_dir/'results.csv',cache if cache.exists() else None)
            self.setWindowTitle(APP_NAME); self.statusBar().showMessage(self._t('Analysis project opened: ','分析项目已打开：')+path)
        except Exception as e:
            QtWidgets.QMessageBox.critical(self,self._t('Open project failed','打开项目失败'),str(e))

    def _simplified_results_df(self):
        """The exact 28-column H1/H2/P1/P2 final.csv schema."""
        from .final_exports import build_final_table, normalize_sample_name
        if not hasattr(self,'all_df') or self.all_df.empty:
            return pd.DataFrame()
        src=self._filtered_results().copy()
        if src.empty:return pd.DataFrame()
        cutoff=float(self.score_filter.value()) if hasattr(self,'score_filter') else float(self.method.get('score_threshold',0))
        if 'score' in src.columns:
            from .score_selection import score_mask
            src=src.loc[score_mask(src.score,cutoff,self.method.get('score_operator','>'),glycan=self.method.get('extraction_mode_type','Glycan')=='Glycan')].copy()
        if src.empty:return pd.DataFrame()
        sample=normalize_sample_name(Path(self.current_mzml).stem) if self.current_mzml else 'Sample'
        if 'instrument_mode' in src and src.instrument_mode.eq('RNA').all():
            from .final_exports import build_rna_final_table
            return build_rna_final_table(src,sample,getattr(self,'_results_library',None) or self.current_library)
        if self.ms2_scans is None and not ('ms2_evidence_loaded' in src and src['ms2_evidence_loaded'].fillna(False).astype(bool).all()):
            QtWidgets.QMessageBox.warning(self,'MS2 evidence unavailable',
                'Final export requires evaluated MS2 evidence to distinguish √ from ×. '
                'Load the original mzML with MS2 and run MS2 matching first. '
                'No negative MS2 calls have been fabricated.')
            return pd.DataFrame()
        if 'ms2_selected_diagnostic_peak_count' not in src or src['ms2_selected_diagnostic_peak_count'].isna().any():
            if self.ms2_scans is None:
                QtWidgets.QMessageBox.warning(self,'MS2 count unavailable','Load MS2 scans to recount diagnostic peaks for this older result. Quantitation does not need to be rerun.')
                return pd.DataFrame()
            from glycanextract.core.diagnostics import annotate_features
            src=annotate_features(src,self.ms2_scans,self.method,library_path=getattr(self,'_results_library',None) or self.current_library)
        return build_final_table(src,sample,getattr(self,'_results_library',None) or self.current_library,self._ms2_status_for_row,self._ms2_status_detail)

    def _export_abundance_csv(self):
        """Export all selected-library subtype volume abundances for this sample."""
        from .final_exports import summarize_abundance, write_abundance_csv
        table=self._simplified_results_df()
        if table.empty:
            QtWidgets.QMessageBox.information(self,'Abundance','No nonzero results are available.');return
        path,_=QtWidgets.QFileDialog.getSaveFileName(self,'Export library-subtype abundance', 'GlycoRNA-EX_abundance.csv','CSV (*.csv)')
        if path:
            write_abundance_csv(summarize_abundance(table, getattr(self,'_results_library',None) or self.current_library),path)
            self.statusBar().showMessage('Abundance exported: '+path)

    def _export_combined_abundance_csv(self):
        """Choose multiple previously exported final result CSV files and make H1/H2/P1/P2 columns."""
        from .final_exports import summarize_abundance
        files,_=QtWidgets.QFileDialog.getOpenFileNames(self,'Select final result CSV files','','CSV (*.csv)')
        if not files:return
        try:
            frames=[pd.read_csv(f,encoding='utf-8-sig',dtype={'Glycan Code':str},low_memory=False) for f in files]
            table=pd.concat(frames,ignore_index=True)
            result=summarize_abundance(table, getattr(self,'_results_library',None) or self.current_library)
            path,_=QtWidgets.QFileDialog.getSaveFileName(self,'Save combined abundance','GlycoRNA-EX_combined_abundance.csv','CSV (*.csv)')
            if path:
                from .final_exports import write_abundance_csv
                write_abundance_csv(result,path)
                self.statusBar().showMessage('Combined abundance exported: '+path)
        except Exception as e:
            QtWidgets.QMessageBox.critical(self,'Abundance export failed',str(e))

    def _export_results_csv(self):
        if self._batch_result:self._export_batch_csv();return
        out=self._simplified_results_df()
        if out.empty:
            QtWidgets.QMessageBox.information(self,self._t('Export Results','导出结果'),self._t('No analysis results are available.','当前没有分析结果。')); return
        default='GlycoRNA-EX_results.csv'
        if self.current_mzml: default=Path(self.current_mzml).stem+'_GlycoRNA-EX_results.csv'
        path,_=QtWidgets.QFileDialog.getSaveFileName(self,self._t('Export Simplified Results CSV','导出简化结果 CSV'),default,'CSV (*.csv)')
        if not path:return
        from .final_exports import write_final_csv
        write_final_csv(out,path)
        from .final_exports import summarize_abundance, write_abundance_csv
        abundance_path=str(Path(path).with_name(Path(path).stem+'_Abundance.csv'))
        write_abundance_csv(summarize_abundance(out, getattr(self,'_results_library',None) or self.current_library),abundance_path)
        self.statusBar().showMessage('Final and Abundance CSVs exported: '+path+' | '+abundance_path)

    def _export_results_xlsx(self):
        if self._batch_result:self._export_batch_excel();return
        out=self._simplified_results_df()
        if out.empty:
            QtWidgets.QMessageBox.information(self,self._t('Export Results','导出结果'),self._t('No analysis results are available.','当前没有分析结果。')); return
        default='GlycoRNA-EX_results.xlsx'
        if self.current_mzml: default=Path(self.current_mzml).stem+'_GlycoRNA-EX_results.xlsx'
        path,_=QtWidgets.QFileDialog.getSaveFileName(self,self._t('Export Simplified Results Excel','导出简化结果 Excel'),default,'Excel Workbook (*.xlsx)')
        if not path:return
        try:
            from openpyxl import Workbook
            from openpyxl.styles import Font, PatternFill, Alignment
            from openpyxl.utils import get_column_letter
            wb=Workbook(); ws=wb.active; ws.title='Results'
            ws.append(list(out.columns))
            for row in out.itertuples(index=False,name=None): ws.append(list(row))
            fill=PatternFill('solid',fgColor='1F4E78'); font=Font(color='FFFFFF',bold=True)
            for c in ws[1]: c.fill=fill; c.font=font; c.alignment=Alignment(horizontal='center',vertical='center')
            ws.freeze_panes='A2'; ws.auto_filter.ref=ws.dimensions
            for i,name in enumerate(out.columns,1):
                ws.column_dimensions[get_column_letter(i)].width=max(14,min(28,len(name)+2))
                for cells in ws.iter_rows(min_row=2,min_col=i,max_col=i):
                    cell=cells[0]
                    if name in ('MS1 Score (0-100)','Glycan Score','RNA Score','Isotope Distribution Score'):cell.number_format='0.00'
                    elif name.endswith(' (%)'):cell.number_format='0.00'
                    elif 'Abundance' in name:cell.number_format='0.000000'
                    elif name in ['Height','Volume','Peak Area']:cell.number_format='0.00E+00'
                    elif 'm/z' in name:cell.number_format='0.000000'
                    elif 'RT' in name or name in ('Scan Time (min)','Scan Start (min)','Scan End (min'):cell.number_format='0.000'
                    elif 'ppm' in name:cell.number_format='0.00'

            wb.save(path)
            from .final_exports import summarize_abundance, write_abundance_csv
            abundance_path=str(Path(path).with_name(Path(path).stem+'_Abundance.csv'))
            write_abundance_csv(summarize_abundance(out, getattr(self,'_results_library',None) or self.current_library),abundance_path)
            self.statusBar().showMessage('Final Excel and Abundance CSV exported: '+path+' | '+abundance_path)
        except Exception as e:
            QtWidgets.QMessageBox.critical(self,self._t('Excel export failed','Excel 导出失败'),str(e))

    def _export_advanced_results_csv(self):
        if not hasattr(self,'all_df') or self.all_df.empty:
            QtWidgets.QMessageBox.information(self,self._t('Export Results','导出结果'),self._t('No analysis results are available.','当前没有分析结果。')); return
        default='GlycoRNA-EX_advanced_debug_results.csv'
        if self.current_mzml: default=Path(self.current_mzml).stem+'_GlycoRNA-EX_advanced_debug_results.csv'
        path,_=QtWidgets.QFileDialog.getSaveFileName(self,self._t('Export Advanced / Debug CSV','导出高级 / 调试 CSV'),default,'CSV (*.csv)')
        if not path:return
        out=self._filtered_results().drop(columns=['relative_abundance_pct','_display_height','_display_volume','_display_peak_area'],errors='ignore').copy()
        for metric in ['height','volume','peak_area']:
            column=metric+'_abundance_pct'
            if metric in out and column in out:
                values=out.pop(column);out.insert(out.columns.get_loc(metric)+1,column,values)
        if 'library_file' not in out.columns: out['library_file']=self.library_name
        if 'library_source' not in out.columns: out['library_source']=self.library_source
        out.to_csv(path,index=False,encoding='utf-8-sig')
        self.statusBar().showMessage(self._t('Advanced/debug results exported: ','高级 / 调试结果已导出：')+path)

    def _export_overview_svg(self):
        if not hasattr(self,'all_df') or self.all_df.empty:
            QtWidgets.QMessageBox.information(self,self._t('Export SVG','导出 SVG'),self._t('Run analysis first; SVG uses the measured MS1 XIC.','请先运行分析；SVG 使用真实 MS1 XIC 数据。')); return
        accepted=self._filtered_results().copy()
        if accepted.empty:
            QtWidgets.QMessageBox.information(self,self._t('Export SVG','导出 SVG'),self._t('No glycan peaks satisfy the current filters.','当前筛选没有糖型峰。')); return
        default='GlycoRNA-EX_glycan_overview.svg'
        if self.current_mzml: default=Path(self.current_mzml).stem+'_glycan_overview.svg'
        path,_=QtWidgets.QFileDialog.getSaveFileName(self,self._t('Export glycan overview SVG','导出糖型总览 SVG'),default,'SVG (*.svg)')
        if not path:return
        missing=[int(i) for i in accepted.cache_index if self.cache is None or f'rt_{int(i)}' not in self.cache]
        if missing:
            if not self.current_mzml or not Path(self.current_mzml).exists():
                QtWidgets.QMessageBox.warning(self,'SVG',self._t('Locate the source data to extract chromatograms for all filtered peaks.','请定位原数据，以提取全部筛选峰的色谱。'));return
            self._pending_svg=(Path(path),accepted.copy())
            config={'input':self.current_mzml,'library':str(self.current_library),'method':dict(self.method),'operation':'xic','results_csv':self._last_result_path,'indices':[int(i) for i in accepted.cache_index]}
            self._start_job(config);return
        self._write_overview_svg(Path(path),accepted)
        self.statusBar().showMessage(self._t(f'SVG exported: {path} ({len(accepted)} filtered glycan peaks)',f'SVG 已导出：{path}（{len(accepted)} 个筛选糖型峰）'))

    def _write_overview_svg(self,path,df):
        # Standalone vector SVG: numeric glycan codes only; no glycan cartoons or raster embedding.
        W,H=1800,1000; L,R,T,B=105,45,105,105; PW=W-L-R; PH=H-T-B
        label_mask=self._overlap_label_mask(df)
        traces=[]; xmin=float('inf'); xmax=float('-inf'); ymax=1.0
        for j,(_,r) in enumerate(df.iterrows()):
            ci=int(r.get('cache_index',j)); key=f'rt_{ci}'
            if key not in self.cache: raise ValueError(self._t('Some filtered chromatograms have not been extracted. Extract all filtered peaks first.','当前筛选中仍有未提取的色谱，请先提取全部筛选色谱。'))
            x,y=self._display_trace(r,ci)
            if not len(x): continue
            xmin=min(xmin,float(np.min(x))); xmax=max(xmax,float(np.max(x))); ymax=max(ymax,float(np.max(y)))
            traces.append((j,r,ci,x,y,self.color_overrides.get(ci,self._default_feature_color(r,ci))))
        if not traces: raise ValueError(self._t('No XIC data available for SVG.','没有可用于 SVG 的 XIC 数据'))
        if xmax<=xmin: xmax=xmin+1
        ymax*=1.32
        sx=lambda x:L+(float(x)-xmin)/(xmax-xmin)*PW
        sy=lambda y:T+PH-(float(y)/ymax)*PH
        sample=Path(self.current_mzml).name if self.current_mzml else 'GlycoRNA-EX result'
        e=[]; a=e.append
        a('<?xml version="1.0" encoding="UTF-8"?>')
        a(f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">')
        a('<rect width="100%" height="100%" fill="white"/>')
        a('<style>text{font-family:Segoe UI,Arial,sans-serif;fill:#111}.axis{stroke:#111;stroke-width:2}.tick{stroke:#d5d5d5;stroke-width:1}.trace{fill:none;stroke-width:2.0;stroke-linejoin:round;stroke-linecap:round}.guide{stroke:#777;stroke-width:1;stroke-dasharray:4 4}</style>')
        a(f'<text x="{W/2}" y="42" text-anchor="middle" font-size="28" font-weight="700">GlycoRNA-EX — MS1 Glycan XIC Overview (+H, z ≤ {int(self.method.get("max_charge",3))})</text>')
        a(f'<text x="{L}" y="72" font-size="16">{escape(sample)} | Filtered features | MS1-only | +H only | max charge {int(self.method.get("max_charge",3))} | {escape(str(self.method["ppm"]))} ppm</text>')
        # axes + ticks
        a(f'<line class="axis" x1="{L}" y1="{T+PH}" x2="{L+PW}" y2="{T+PH}"/><line class="axis" x1="{L}" y1="{T}" x2="{L}" y2="{T+PH}"/>')
        for k in range(11):
            grid_x=L+PW*k/10;a(f'<line class="tick" x1="{grid_x:.1f}" y1="{T}" x2="{grid_x:.1f}" y2="{T+PH}"/>')
            xv=xmin+(xmax-xmin)*k/10; xx=sx(xv); a(f'<line class="tick" x1="{xx:.1f}" y1="{T+PH}" x2="{xx:.1f}" y2="{T+PH+7}"/><text x="{xx:.1f}" y="{T+PH+29}" text-anchor="middle" font-size="14">{xv:.1f}</text>')
        for k in range(6):
            grid_y=T+PH-PH*k/5;a(f'<line class="tick" x1="{L}" y1="{grid_y:.1f}" x2="{L+PW}" y2="{grid_y:.1f}"/>')
            frac=k/5; yy=T+PH-frac*PH; a(f'<line class="tick" x1="{L-7}" y1="{yy:.1f}" x2="{L}" y2="{yy:.1f}"/><text x="{L-13}" y="{yy+5:.1f}" text-anchor="end" font-size="14">{frac*ymax:.2e}</text>')
        a(f'<text x="{L+PW/2}" y="{H-30}" text-anchor="middle" font-size="20">Retention Time (min)</text>')
        a(f'<text x="28" y="{T+PH/2}" text-anchor="middle" font-size="20" transform="rotate(-90 28 {T+PH/2})">Intensity</text>')
        levels=[]
        opacity=float(self.display_options.get('fill_alpha',95))/255. if self.display_options.get('fill',True) else 0.
        for j,r,ci,x,y,color in traces:
            pts=' '.join(f'{sx(xx):.2f},{sy(yy):.2f}' for xx,yy in zip(x,y))
            poly=f'{sx(x[0]):.2f},{sy(0):.2f} '+pts+f' {sx(x[-1]):.2f},{sy(0):.2f}'
            fill_color=_lighten_color(color,0.55).name(); a(f'<polygon points="{poly}" fill="{fill_color}" fill-opacity="{opacity:.6f}" stroke="none"/>')
        for j,r,ci,x,y,color in traces:
            pts=' '.join(f'{sx(xx):.2f},{sy(yy):.2f}' for xx,yy in zip(x,y))
            a(f'<polyline class="trace" stroke="{color}" points="{pts}"/>')
            if label_mask[j] and self.display_options.get('labels',True):
                ap=int(np.argmin(np.abs(x-self._feature_display_rt(r)))); ax=float(x[ap]); ay=float(y[ap]); xx=sx(ax); peak_y=sy(ay); label_y=max(T+22,peak_y-18)
                a(f'<line class="guide" x1="{xx:.1f}" y1="{peak_y:.1f}" x2="{xx:.1f}" y2="{label_y+4:.1f}"/>')
                code=escape(str(r.code)); rotation=f' transform="rotate(-90 {xx:.1f} {label_y:.1f})"' if self.display_options.get('vertical_labels',True) else ''; a(f'<text x="{xx:.1f}" y="{label_y:.1f}" font-size="15" font-weight="700" style="fill:{color}" text-anchor="start"{rotation}>{code}</text>')
        a(f'<text x="{L}" y="{H-8}" font-size="13">All selected XIC traces retained; overlapping same-glycan labels use the best MS1-scoring charge state. Fill is display only.</text>')
        a('</svg>')
        path.write_text('\n'.join(e),encoding='utf-8')

    def _sync_score_filter_widget(self):
        if hasattr(self,'score_filter'):
            self.score_filter.blockSignals(True)
            self.score_filter.setDecimals(2 if self.method.get('extraction_mode_type','Glycan')=='Glycan' else 4)
            self.score_filter.setValue(float(self.method.get('score_threshold',0.0)))
            self.score_filter.blockSignals(False)
            self.score_operator.blockSignals(True);self.score_operator.setCurrentText(self.method.get('score_operator','>'));self.score_operator.blockSignals(False)

    def _score_filter_changed(self, value):
        self.method['score_threshold']=float(value)
        self._refresh_method_summary();self._sync_inline_settings()
        self._apply_unified_display_cutoff()
        self._queue_result_refresh()
        if hasattr(self,'_filtered_df'):
            self.statusBar().showMessage(self._t(
                f"Score {self.method.get('score_operator','>')} {float(value):g}: updating display; no reanalysis needed.",
                f"分数 {self.method.get('score_operator','>')} {float(value):g}：正在更新显示，无需重新检测。"))

    def _score_operator_changed(self,value):
        self.method['score_operator']=value;self._refresh_method_summary();self._sync_inline_settings();self._queue_result_refresh()

    def _queue_result_refresh(self):
        """Coalesce rapid threshold edits into one GUI update, without changing filters."""
        timer=getattr(self,'_result_refresh_timer',None)
        if timer is None:
            timer=self._result_refresh_timer=QtCore.QTimer(self)
            timer.setSingleShot(True);timer.timeout.connect(self._refresh_result_view)
        timer.start(30)

    def _apply_unified_display_cutoff(self):
        # Acceptance is the native >=80 status; the display cutoff does not rewrite it.
        if hasattr(self,'all_df') and 'acceptance_status' not in self.all_df:
            self.all_df['acceptance_status']=np.where(self.all_df.score>=80,'Accepted','Review')

    def _filtered_results(self):
        rows=self._score_pool()
        for key,choices in getattr(self,'_column_filters',{}).items():
            if key in rows.columns:rows=rows[rows[key].fillna('').astype(str).isin(choices)]
        return rows

    def _refresh_result_view(self):
        if not hasattr(self,'all_df'):return
        self._page=0;self._filtered_df=self._filtered_results();self._show_result_page()

    def load_results(self,path,xic_cache=None):
        if hasattr(self,'_prefetched_df'):
            self.all_df=self._prefetched_df;del self._prefetched_df
        else:
            from glycanextract.core.candidate_io import read_candidates
            mode = self.method.get('extraction_mode_type','Glycan')
            self.all_df = read_candidates(path, mode, include_baseline=True).sort_values('rt').reset_index(drop=True)
        if not getattr(self,'_analysis_config',None) and not getattr(self,'_results_library',None): self._results_library=self.current_library
        if 'feature_id' not in self.all_df:self.all_df['feature_id']=np.arange(1,len(self.all_df)+1)
        if self.cache is not None:self.cache.close()
        # A new result archive must never reuse paths from a previous run, even
        # when Python reuses the old archive object's memory address.
        self._display_trace_cache={};self._overview_path_cache=None;self._display_cache_identity=None
        self._last_result_path=str(path); self._last_xic_cache=str(xic_cache) if xic_cache else None; self.cache=np.load(xic_cache) if xic_cache else None
        if 'cache_index' not in self.all_df.columns: self.all_df['cache_index']=np.arange(len(self.all_df))
        if 'instrument_mode' in self.all_df and self.all_df.instrument_mode.eq('RNA').all():
            from glycanextract.core.rna_feature_identity import consolidate_rna_quant_features
            self.all_df=consolidate_rna_quant_features(self.all_df).reset_index(drop=True)
        self._apply_unified_display_cutoff()
        self._refresh_result_view()
        if self.ms2_loaded_path != self.current_mzml:self.ms2_scans=None;self.ms2_status_by_key={};self._ms2_display_cache={};self._ms2_cache_ready=False

    def _display_trace(self, r, ci):
        """Independent bounded peak with zero closures, exclusively for display."""
        if self.cache is None or f'rt_{ci}' not in self.cache:
            return np.asarray([float(r.rt)]),np.asarray([float(r.height)])
        x=np.asarray(self.cache[f'rt_{ci}'],float)
        y=np.clip(np.asarray(self.cache[f'raw_{ci}'],float),0,None)
        valid=np.isfinite(x)&np.isfinite(y);x=x[valid];y=y[valid]
        from .peak_display import isolated_peak_trace,baseline_corrected_peak_trace,feature_bounds
        start,end=feature_bounds(r)
        if r.get('instrument_mode')=='RNA' and 'rna_display_rt_start' in r:
            return isolated_peak_trace(x,y,start,end,float(r.get('rna_display_apex_rt',self._feature_display_rt(r))))
        if r.get('instrument_mode')=='Glyco-nucleoside':
            from .peak_display import integrated_peak_trace
            return integrated_peak_trace(x,y,start,end)
        if r.get('_final_baseline'):
            return baseline_corrected_peak_trace(x,y,start,end,r['_final_baseline'])
        return isolated_peak_trace(x,y,start,end,None if r.get('_final_boundary',False) else self._feature_display_rt(r))

    def _render_dataframe(self,df):
        self.df=df.copy().reset_index(drop=True)
        label_mask=self._overlap_label_mask(self.df)
        self.table.blockSignals(True); self.table.setRowCount(len(self.df)); self.chrom.clear(); self.curves=[]; self.fills=[]; self.labels=[]; self.label_levels=[]; self.xicroot.takeChildren()
        prepared=[]
        for i,r in self.df.iterrows():
            if i%20==0:QtWidgets.QApplication.processEvents(QtCore.QEventLoop.ExcludeUserInputEvents)
            ci=int(r.get('cache_index',i)); color=self.color_overrides.get(ci,self._default_feature_color(r,ci)); check=QtWidgets.QTableWidgetItem(); check.setFlags(check.flags()|QtCore.Qt.ItemIsUserCheckable); check.setCheckState(QtCore.Qt.Checked); self.table.setItem(i,0,check)
            c=QtWidgets.QTableWidgetItem('■'); c.setTextAlignment(QtCore.Qt.AlignCenter); c.setForeground(QtGui.QColor(color)); c.setData(QtCore.Qt.UserRole,color); self.table.setItem(i,1,c)
            x,y=self._display_trace(r,ci)
            volume=float(r.get('_display_volume',0.0)); area=float(r.get('_display_peak_area',0.0)); qs=float(r.get('quant_rt_start',r.get('peak_start_rt',r.rt))); qe=float(r.get('quant_rt_end',r.get('peak_end_rt',r.rt)))
            if r.get('_final_boundary',False):qs,qe=float(r.peak_start_rt),float(r.peak_end_rt)
            from glycanextract.core.rna_rules import display_code
            label_code=display_code(r) if r.get('instrument_mode')=='RNA' else str(r.code)
            status=str(getattr(r,'acceptance_status','Accepted')); conf='High' if status=='Accepted' else ('Ambiguous' if status=='Ambiguous' else 'Review')
            isotope_score=pd.to_numeric(pd.Series([r.get('isotope_pattern_score',np.nan)]),errors='coerce').iloc[0]
            isotope_text=f'{isotope_score:.2f}' if pd.notna(isotope_score) else '—'
            vals=[label_code,f'{self._feature_display_rt(r):.3f}',f'{r.observed_mz:.4f}',str(int(r.charge)),f'{r._display_height:.3g}',self._abundance_text(r.height_abundance_pct),f'{volume:.3g}',self._abundance_text(r.volume_abundance_pct),f'{area:.3g}',self._abundance_text(r.peak_area_abundance_pct),f'{qs:.3f}',f'{qe:.3f}',f'{r.score:.1f}',isotope_text,status,conf]
            for j,v in enumerate(vals,2): self.table.setItem(i,j,QtWidgets.QTableWidgetItem(v))
            status_ms2=self._ms2_status_for_row(r)
            cell=QtWidgets.QTableWidgetItem(status_ms2);cell.setTextAlignment(QtCore.Qt.AlignCenter)
            cell.setForeground(QtGui.QColor('#188b52' if status_ms2=='√' else '#b24242' if status_ms2=='×' else '#6a7280'))
            self.table.setItem(i,18,cell)
            for column,key in [(19,'glycan_diagnostic_ion_types'),(20,'neuac_diagnostic_ions'),(21,'neugc_diagnostic_ions')]:
                if r.get('instrument_mode')=='RNA' and column==19:key='rna_diagnostic_ions'
                text=r.get(key,'');text='' if pd.isna(text) else str(text);cell=QtWidgets.QTableWidgetItem(text);cell.setToolTip(text);self.table.setItem(i,column,cell)
            value=r.get('ms2_selected_diagnostic_peak_count',None)
            self.table.setItem(i,22,QtWidgets.QTableWidgetItem(str(int(value)) if pd.notna(value) else '—'))
            prepared.append((i,r,ci,color,x,y))
            child=QtWidgets.QTreeWidgetItem([label_code]); child.setCheckState(0,QtCore.Qt.Checked); child.setForeground(0,QtGui.QBrush(QtGui.QColor(color))); self.xicroot.addChild(child)
        # Draw all translucent fills first. This prevents a later feature fill from
        # painting over an earlier feature outline (the old 5411 "color change").
        for i,r,ci,color,x,y in prepared:
            if i%20==0:QtWidgets.QApplication.processEvents(QtCore.QEventLoop.ExcludeUserInputEvents)
            base=pg.PlotDataItem(x,np.zeros_like(y)); self.chrom.addItem(base)
            ghost=pg.PlotDataItem(x,y,pen=None); self.chrom.addItem(ghost)
            q=_lighten_color(color,0.55); fill=pg.FillBetweenItem(ghost,base,brush=pg.mkBrush(q.red(),q.green(),q.blue(),int(self.display_options['fill_alpha']) if self.display_options['fill'] else 0)); self.chrom.addItem(fill); self.fills.append((fill,base,ghost))
        # Outlines are always above every fill, so one feature has one stable color.
        for i,r,ci,color,x,y in prepared:
            if i%20==0:QtWidgets.QApplication.processEvents(QtCore.QEventLoop.ExcludeUserInputEvents)
            curve=self.chrom.plot(x,y,pen=pg.mkPen(color,width=float(self.display_options['line_width']))); curve.setZValue(20); self.curves.append(curve)
            apex=int(np.argmin(np.abs(x-self._feature_display_rt(r)))) if len(y) else 0; lx=float(x[apex]) if len(x) else r.rt; ly=float(y[apex]) if len(y) else r.height
            label_text=display_code(r) if r.get('instrument_mode')=='RNA' else str(r.code); label=pg.TextItem(label_text,color=color,anchor=(0.5,1)); label.setAngle(90 if self.display_options['vertical_labels'] else 0); label.setFont(QtGui.QFont('Segoe UI',9,QtGui.QFont.Bold)); label.setPos(lx,ly*1.08); label.setZValue(30); label.setVisible(bool(label_mask[i]) and bool(self.display_options['labels'])); self.chrom.addItem(label); self.labels.append(label)
        self.table.blockSignals(False); self.table.resizeColumnsToContents(); self.table.horizontalHeader().setStretchLastSection(True); self.chrom.enableAutoRange(); ymax=max([float(c.getData()[1].max()) for c in self.curves if c.getData()[1] is not None and len(c.getData()[1])]+[1]); self.chrom.setYRange(0,ymax*1.30,padding=0); self.chrom.getViewBox().setLimits(xMin=0.0,yMin=0.0)
        if len(self.df):
            self.table.selectRow(0)
            # Keep the total and isotope-distribution score columns in view
            # when the result table is first populated.
            isotope_header=self._t('Isotope Distribution Score','同位素分布评分')
            for column in range(self.table.columnCount()):
                if self.table.model().headerData(column,QtCore.Qt.Horizontal,QtCore.Qt.DisplayRole)==isotope_header:
                    self.table.scrollTo(self.table.model().index(0,column),QtWidgets.QAbstractItemView.PositionAtCenter)
                    break

    def _apply_color_to_rows(self,rows,c):
        for row in rows:
            if row<0 or row>=self.table.rowCount(): continue
            item=self.table.item(row,1); item.setForeground(c); item.setData(QtCore.Qt.UserRole,c.name()); ci=int(self.df.iloc[row].get('cache_index',row)); self.color_overrides[ci]=c.name(); self.curves[row].setPen(pg.mkPen(c,width=float(self.display_options['line_width']))); self.labels[row].setColor(c); self.xicroot.child(row).setForeground(0,QtGui.QBrush(c)); fill,base,ghost=self.fills[row]; fq=_lighten_color(c.name(),0.55); fill.setBrush(pg.mkBrush(fq.red(),fq.green(),fq.blue(),int(self.display_options['fill_alpha']) if self.display_options['fill'] else 0))

    def _batch_edit_color(self):
        """Edit per-feature colors, or assign one color to any checked set of features.

        Color edits are staged in this dialog and only applied when the user presses
        Apply/OK. This is a display-only operation; it never changes analysis values.
        """
        dlg=QtWidgets.QDialog(self)
        dlg.setWindowTitle(self._t('Feature Color Settings','糖型颜色设置'))
        dlg.resize(720,560)
        outer=QtWidgets.QVBoxLayout(dlg)
        hint=QtWidgets.QLabel(self._t(
            'Check the features that should share one color, or set a color individually for each feature.',
            '勾选需要统一颜色的糖型并应用同一颜色；也可以逐条单独设置颜色。'))
        hint.setWordWrap(True); outer.addWidget(hint)
        selected_main={i.row() for i in self.table.selectionModel().selectedRows()}
        grid=QtWidgets.QTableWidget(len(self.df),5,dlg)
        grid.setHorizontalHeaderLabels([
            self._t('Apply same color','统一设置'), self._t('Feature / Glycan','糖型'),
            'RT (min)', 'm/z', self._t('Individual color','单独颜色')])
        grid.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectRows)
        grid.setEditTriggers(QtWidgets.QAbstractItemView.NoEditTriggers)
        grid.setAlternatingRowColors(True)
        staged={}
        check_items=[]
        for row in range(len(self.df)):
            r=self.df.iloc[row]
            ck=QtWidgets.QTableWidgetItem(); ck.setFlags(QtCore.Qt.ItemIsEnabled|QtCore.Qt.ItemIsUserCheckable)
            ck.setCheckState(QtCore.Qt.Checked if row in selected_main else QtCore.Qt.Unchecked)
            grid.setItem(row,0,ck); check_items.append(ck)
            code=QtWidgets.QTableWidgetItem(str(r.get('code',r.get('rna_code',''))))
            grid.setItem(row,1,code)
            grid.setItem(row,2,QtWidgets.QTableWidgetItem(f"{float(r.get('rt',0) or 0):.4f}"))
            grid.setItem(row,3,QtWidgets.QTableWidgetItem(f"{float(r.get('observed_mz',0) or 0):.5f}"))
            ci=int(r.get('cache_index',row)); color=QtGui.QColor(self.color_overrides.get(ci,self._default_feature_color(r,ci)))
            staged[row]=color.name()
            b=QtWidgets.QPushButton('■  '+color.name().upper()); b.setProperty('feature_row',row)
            b.setStyleSheet(f'QPushButton{{color:{color.name()};font-weight:700;text-align:left;padding:4px 8px}}')
            b.clicked.connect(lambda checked=False, rr=row, btn=b: choose_individual(rr,btn))
            grid.setCellWidget(row,4,b)
        grid.verticalHeader().setVisible(False)
        grid.setColumnWidth(0,115); grid.setColumnWidth(1,180); grid.setColumnWidth(2,90); grid.setColumnWidth(3,110); grid.horizontalHeader().setStretchLastSection(True)
        outer.addWidget(grid,1)

        def paint_button(btn, value):
            qc=QtGui.QColor(value)
            btn.setText('■  '+qc.name().upper())
            btn.setStyleSheet(f'QPushButton{{color:{qc.name()};font-weight:700;text-align:left;padding:4px 8px}}')

        def choose_individual(row, btn):
            current=QtGui.QColor(staged[row])
            chosen=QtWidgets.QColorDialog.getColor(current,dlg,self._t('Set color for this feature','设置此糖型的颜色'))
            if chosen.isValid():
                staged[row]=chosen.name(); paint_button(btn,chosen.name())

        # Python closures above are resolved when the buttons are clicked, after
        # both helper functions have been created.
        controls=QtWidgets.QHBoxLayout()
        same_btn=QtWidgets.QPushButton(self._t('Choose shared color…','选择统一颜色…'))
        apply_checked=QtWidgets.QPushButton(self._t('Apply to checked features','应用到勾选糖型'))
        shared={'color':None}
        def choose_shared():
            checked_rows=[i for i,item in enumerate(check_items) if item.checkState()==QtCore.Qt.Checked]
            if not checked_rows:
                QtWidgets.QMessageBox.information(dlg,self._t('Feature colors','糖型颜色'),self._t('Check at least one feature first.','请先勾选至少一个糖型。')); return
            initial=QtGui.QColor(shared['color'] or staged[checked_rows[0]])
            chosen=QtWidgets.QColorDialog.getColor(initial,dlg,self._t('Choose a shared color','选择统一颜色'))
            if chosen.isValid(): shared['color']=chosen.name(); same_btn.setText(self._t('Shared color: ','统一颜色：')+chosen.name().upper()); same_btn.setStyleSheet(f'color:{chosen.name()};font-weight:700')
        def apply_shared():
            if not shared['color']:
                choose_shared()
                if not shared['color']: return
            checked_rows=[i for i,item in enumerate(check_items) if item.checkState()==QtCore.Qt.Checked]
            if not checked_rows:
                QtWidgets.QMessageBox.information(dlg,self._t('Feature colors','糖型颜色'),self._t('Check at least one feature first.','请先勾选至少一个糖型。')); return
            for rr in checked_rows:
                staged[rr]=shared['color']
                btn=grid.cellWidget(rr,4); paint_button(btn,shared['color'])
        same_btn.clicked.connect(choose_shared); apply_checked.clicked.connect(apply_shared)
        controls.addWidget(same_btn); controls.addWidget(apply_checked); controls.addStretch(1)
        outer.addLayout(controls)
        buttons=QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.Ok|QtWidgets.QDialogButtonBox.Cancel)
        buttons.button(QtWidgets.QDialogButtonBox.Ok).setText(self._t('Apply and close','应用并关闭'))
        buttons.button(QtWidgets.QDialogButtonBox.Cancel).setText(self._t('Cancel','取消'))
        buttons.accepted.connect(dlg.accept); buttons.rejected.connect(dlg.reject); outer.addWidget(buttons)
        if dlg.exec()==QtWidgets.QDialog.Accepted:
            changed=[row for row,value in staged.items() if value != QtGui.QColor(self.table.item(row,1).data(QtCore.Qt.UserRole)).name()]
            for row in changed: self._apply_color_to_rows([row],QtGui.QColor(staged[row]))

    def _edit_color(self,row,col):
        if col!=1:return
        item=self.table.item(row,col); old=item.data(QtCore.Qt.UserRole); c=QtWidgets.QColorDialog.getColor(QtGui.QColor(old),self,self._t('Change peak color','修改峰颜色'))
        if c.isValid(): self._apply_color_to_rows([row],c)

    def _visibility_changed(self,item):
        if item.column()!=0:return
        i=item.row(); visible=item.checkState()==QtCore.Qt.Checked; self.curves[i].setVisible(visible); self.labels[i].setVisible(visible and bool(self._overlap_label_mask(self.df)[i]) and bool(self.display_options['labels'])); self.fills[i][0].setVisible(visible); self.fills[i][1].setVisible(visible); self.fills[i][2].setVisible(visible); self.xicroot.child(i).setCheckState(0,QtCore.Qt.Checked if visible else QtCore.Qt.Unchecked)

    def _show_ms1_score_breakdown(self):
        if not hasattr(self,'df') or self.df.empty:
            QtWidgets.QMessageBox.information(self,'MS1 score',self._t('No results','尚无结果')); return
        rows=self.table.selectionModel().selectedRows()
        r=self.df.iloc[rows[0].row() if rows else 0]
        labels=[('Mass ppm error','ppm'),('Mass offset (ppm)','score_mass_offset_ppm'),
                ('MS1 raw score','raw_ms1_score'),('MFE probability','mfe_probability'),
                ('Isotope cosine','isotope_cosine'),('Peak purity','peak_purity'),
                ('Support scans','support_scans'),('Isotope ratio quality','isotope_ratio_quality'),
                ('Evidence pass (informational)','evidence_pass'),('Competition','competition_status'),
                ('Physics: raw × 0.60','score_physics_raw'),
                ('Physics: MFE probability × 12','score_physics_model'),
                ('Physics: isotope × 9','score_physics_isotope'),
                ('Physics: purity × 8','score_physics_purity'),
                ('Physics: scans × 5','score_physics_scans'),
                ('Physics: ratio × 6','score_physics_ratio'),
                ('Physics: evidence × 12','score_physics_evidence'),
                ('Physics total','score_physics_total'),
                ('Model: base','score_model_base'),
                ('Model: probability × 40','score_model_probability'),
                ('Model: isotope × 5','score_model_isotope'),
                ('Model: purity × 2','score_model_purity'),
                ('Model: missing isotope penalty','score_model_isotope_penalty'),
                ('Model total','score_model_total'),
                ('Winning channel','score_winning_channel'),('Final score (clamped 0-100)','score')]
        dlg=QtWidgets.QDialog(self); dlg.setWindowTitle(self._t('MS1 Score Breakdown','MS1 评分明细'))
        dlg.resize(620,680); lay=QtWidgets.QVBoxLayout(dlg)
        lay.addWidget(QtWidgets.QLabel(f'{r.get("library_name",r.get("code",""))} | RT {float(r.get("rt",0)):.3f} | z={int(r.get("charge",1))}'))
        lay.addWidget(QtWidgets.QLabel(self._t('Score = clamp(max(physical channel, model channel), 0, 100). No hidden pass/fail gate.','总分 = clamp(max(物理证据通道, 模型通道), 0, 100)。无隐藏淘汰条件。')))
        table=QtWidgets.QTableWidget(len(labels),2);table.setHorizontalHeaderLabels([self._t('Evidence','证据'),self._t('Value','数值')])
        for i,(label,key) in enumerate(labels):
            v=r.get(key,'')
            if isinstance(v,(int,float,np.integer,np.floating)) and not isinstance(v,(bool,np.bool_)):
                v=f'{v:.4f}'
            table.setItem(i,0,QtWidgets.QTableWidgetItem(label));table.setItem(i,1,QtWidgets.QTableWidgetItem(str(v)))
        table.horizontalHeader().setStretchLastSection(True);lay.addWidget(table)
        close=QtWidgets.QPushButton(self._t('Close','关闭'));close.clicked.connect(dlg.accept);lay.addWidget(close)
        dlg.exec()

    def _selected(self):
        rows=self.table.selectionModel().selectedRows()
        if not rows:return
        i=rows[0].row(); r=self.df.iloc[i]; ci=int(r.get('cache_index',i)); color=self.table.item(i,1).data(QtCore.Qt.UserRole)
        self.statusBar().showMessage(f'''{r.code} | RT {self._feature_display_rt(r):.3f} min | m/z {r.observed_mz:.5f} | z={int(r.charge)} | Volume {float(r.get("volume",0)):.3g} | Height % {float(r.get('height_abundance_pct',np.nan)):.6f} | Volume % {float(r.get('volume_abundance_pct',np.nan)):.6f} | Area % {float(r.get('peak_area_abundance_pct',np.nan)):.6f} | MS1 Score {r.score:.1f}''')
        self._draw_selected_peak_bounds(r)
        self._update_ms2_for_feature()
        if self.cache is None or f'rt_{ci}' not in self.cache:return
        x,raw=self._display_trace(r,ci); smooth=raw; self.xic.clear(); self._style_plot(self.xic)
        if not len(x):return
        # MassHunter-style display: smooth feature-bounded curve; quantitation is unchanged.
        sc=self.xic.plot(x,raw,pen=pg.mkPen(color,width=2)); zero=pg.PlotDataItem(x,np.zeros_like(raw)); self.xic.addItem(zero); fq=_lighten_color(color,0.55); self.xic.addItem(pg.FillBetweenItem(sc,zero,brush=pg.mkBrush(fq.red(),fq.green(),fq.blue(),95)))
        apex=int(np.argmin(abs(x-float(r.rt)))); self.xic.addItem(pg.InfiniteLine(float(x[apex]),angle=90,pen=pg.mkPen('#555',style=QtCore.Qt.DashLine))); tx=pg.TextItem(f'{r.code}   m/z {r.observed_mz:.4f} (±10 ppm)',color=color,anchor=(0,0)); tx.setFont(QtGui.QFont('Segoe UI',10,QtGui.QFont.Bold)); tx.setPos(float(x.min()),float(raw.max())*1.05); self.xic.addItem(tx); self.xic.setYRange(0,max(float(raw.max())*1.22,1.0),padding=0); self.xic.getViewBox().setLimits(xMin=0.0,yMin=0.0)
        self.spec.clear(); self._style_plot(self.spec)
        if f'spec_mz_{ci}' in self.cache:
            mz=self.cache[f'spec_mz_{ci}']; inten=self.cache[f'spec_int_{ci}']; rt=float(self.cache[f'spec_rt_{ci}'][0])
            if len(mz):
                spectrum_max=max(float(np.max(inten)),1e-20);relative=np.asarray(inten,dtype=float)/spectrum_max*100.
                xx=np.repeat(mz,3); yy=np.column_stack([np.zeros(len(inten)),relative,np.zeros(len(inten))]).ravel(); self.spec.plot(xx,yy,pen=pg.mkPen('#e41a1c',width=1.5))
                z=max(1,int(r.charge)); spacing=1.003355/z; self.spec.setTitle(f'{r.code}   RT: {rt:.3f} min   [M+{z}H]{z}+   m/z: {r.observed_mz:.4f}')
                for k,name in enumerate(['M','M+1','M+2','M+3']):
                    target=float(r.observed_mz)+k*spacing; idx=int(np.argmin(np.abs(mz-target))) if len(mz) else 0
                    if len(mz) and abs(float(mz[idx])-target)<0.03:
                        t=pg.TextItem(f'{float(mz[idx]):.4f}\n({name})',color='#d7191c',anchor=(0.5,1)); t.setPos(float(mz[idx]),min(float(relative[idx])+5,96)); self.spec.addItem(t)
                if len(inten): self.spec.setYRange(0,100,padding=0)
                self.spec.getViewBox().setLimits(xMin=0.0,yMin=0.0)


class MainWindow(ConfirmedGUIMixin, BatchUIMixin, ThreeColumnLayoutMixin, ResultFilteringMixin, MS2DisplayMixin, LegacyMainWindow):
    """Compose the confirmed UI before legacy desktop fallbacks."""
    def __init__(self,*args,**kwargs):
        super().__init__(*args,**kwargs)
        from .ui_language import translate_window
        translate_window(self,'en',self.lang)
        self._sync_live_language()
