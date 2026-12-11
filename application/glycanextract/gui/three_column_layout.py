from glycanextract.core.resources import default_rna_library
"""Desktop layout and display controls; no detection, scoring or integration changes."""
import csv
from pathlib import Path
import numpy as np
import pandas as pd
from PySide6 import QtCore, QtGui, QtWidgets
import pyqtgraph as pg

class MirrorPercentAxis(pg.AxisItem):
    def tickStrings(self,values,scale,spacing):
        return [f'{abs(float(value)):.0f}' for value in values]

class ThreeColumnLayoutMixin:
    def _apply_three_column_layout(self):
        self.method.setdefault('rna_min_m1_trace_correlation',.3)
        self._inline_controls={}; self._inline_updating=False
        docks=self.findChildren(QtWidgets.QDockWidget)
        tabledock=next(d for d in docks if d.widget() and d.widget().isAncestorOf(self.table))
        right=tabledock.widget();right.setParent(None)
        ms2=self.ms2dock.widget(); ms2.setParent(None)
        self.ms1_compare_plot.setParent(None);self.ms2_peak_table.setParent(None);self.ms2_evidence.setParent(None)
        self.ms2_plot.setMinimumHeight(0)
        for d in docks:self.removeDockWidget(d);d.hide()
        self._legacy_docks=docks;self._main_toolbar.hide()
        self.chrom.setParent(None)
        central=QtWidgets.QSplitter(QtCore.Qt.Horizontal);central.setChildrenCollapsible(True)
        left=self._make_inline_settings();central.addWidget(left)
        middle=QtWidgets.QSplitter(QtCore.Qt.Vertical);middle.setChildrenCollapsible(True)
        def panel(title,widget):
            box=QtWidgets.QGroupBox(title);layout=QtWidgets.QVBoxLayout(box);layout.setContentsMargins(5,5,5,5);layout.addWidget(widget);return box
        middle.addWidget(panel(self._t('1  Chromatogram','1  色谱图'),self.chrom))
        self.ms1_compare_plot.getPlotItem().setAxisItems({'left':MirrorPercentAxis(orientation='left')})
        self.ms1_compare_plot.setMinimumHeight(0)
        middle.addWidget(panel(self._t('2  Observed / Theoretical isotopes — M to M+5','2  实测 / 理论同位素 — M 至 M+5'),self.ms1_compare_plot))
        middle.addWidget(panel('3  MS2',ms2))
        diagnostic=QtWidgets.QWidget();lay=QtWidgets.QVBoxLayout(diagnostic);lay.setContentsMargins(0,0,0,0)
        self.ms2_peak_table.setMaximumHeight(16777215);lay.addWidget(self.ms2_peak_table,3);self.ms2_evidence.hide()
        middle.addWidget(panel(self._t('4  Diagnostic ions','4  特征离子'),diagnostic))
        central.addWidget(middle);central.addWidget(panel(self._t('Compounds','化合物列表'),right))
        right.setMinimumWidth(0);left.setMinimumWidth(0)
        self.setCentralWidget(central);self._three_columns=central;self._four_panels=middle
        central.setSizes([405,960,550]);middle.setSizes([180,225,330,165])
        self._sync_inline_settings()
        self._create_confirmed_toolbar()
        self.menuBar().hide()
        # Ignore content size hints at splitter boundaries; let users collapse
        # or expand any pane without application-imposed minimum dimensions.
        for widget in [central,middle,*central.findChildren(QtWidgets.QWidget)]:
            widget.setMinimumSize(0,0);widget.setMaximumSize(16777215,16777215)
            if widget.layout():widget.layout().setSizeConstraint(QtWidgets.QLayout.SetNoConstraint)
        for splitter in (central,middle):
            for index in range(splitter.count()):
                pane=splitter.widget(index);pane.setSizePolicy(QtWidgets.QSizePolicy.Ignored,QtWidgets.QSizePolicy.Ignored)
                splitter.setCollapsible(index,True)
        self.setMinimumSize(0,0)

    def _create_confirmed_toolbar(self):
        tb=QtWidgets.QToolBar('GlycoRNA-EX');tb.setMovable(False);tb.setToolButtonStyle(QtCore.Qt.ToolButtonTextBesideIcon)
        self.insertToolBarBreak(self._main_toolbar)
        self.addToolBar(QtCore.Qt.TopToolBarArea,tb)
        menu_buttons=[]
        for label,items in [
            (self._t('Import','导入'),[(self._t('Open mzML file','打开 mzML 文件'),self._choose_mzml),(self._t('Import multiple mzML files','批量导入 mzML'),self._choose_multiple_inputs)]),
            (self._t('Export','导出'),[(self._t('Export results','导出结果'),self._export_results_csv),(self._t('Export abundance','导出丰度'),self._export_abundance_csv),(self._t('Export merged results','导出合并结果'),self._export_results_csv),(self._t('Export merged abundance','导出合并丰度'),self._export_combined_abundance_csv),(self._t('Export glycan overview SVG','导出糖型总览 SVG'),self._export_overview_svg),(self._t('Export Subtype Abundance Bar Chart','导出 Subtype 丰度柱状图'),self._show_subtype_barplot),(self._t('Export Subtype Comparison Bar Chart','导出 Subtype 对比柱状图'),self._show_subtype_barplot),(self._t('Export Composition Heatmap','导出 Composition 热图'),self._show_composition_heatmap),(self._t('Export Composition Heatmap Matrix CSV','导出 Composition 热图矩阵 CSV'),self._export_composition_matrix),(self._t('Export GlycanDIA format','导出 GlycanDIA 格式'),lambda:self._export_glyconuc_exchange('glycandia')),(self._t('Export NuMoFinder format','导出 NuMoFinder 格式'),lambda:self._export_glyconuc_exchange('numo')),(self._t('Export Skyline format','导出 Skyline 格式'),self._export_skyline)])]:
            btn=QtWidgets.QToolButton();btn.setText(label);btn.setPopupMode(QtWidgets.QToolButton.InstantPopup)
            menu=QtWidgets.QMenu(btn)
            for title,fn in items:
                action=menu.addAction(title,fn)
                if fn==self._show_subtype_barplot:
                    if not hasattr(self,'_subtype_export_actions'):self._subtype_export_actions=[]
                    self._subtype_export_actions.append(('Comparison' in title or '对比' in title,action))
            if any(fn==self._show_subtype_barplot for _,fn in items):
                menu.aboutToShow.connect(self._sync_visualization_export_actions)
            btn.setMenu(menu);tb.addWidget(btn);menu_buttons.append(btn)
        run=QtWidgets.QToolButton();run.setDefaultAction(self.run_action);run.setToolButtonStyle(QtCore.Qt.ToolButtonTextBesideIcon);tb.addWidget(run);tb.addAction(self.cancel_action)
        tb.addSeparator();self._language_buttons=[]
        for lang,label in [('zh',self._t('Chinese','中文')),('en','English')]:
            b=QtWidgets.QToolButton();b.setText(label);b.clicked.connect(lambda _,l=lang:self._set_language(l));tb.addWidget(b);self._language_buttons.append(b)
        self._confirmed_toolbar=tb
        self._inline_export=menu_buttons[1]
        self._import_button=menu_buttons[0]

    def _make_inline_settings(self):
        scroll=QtWidgets.QScrollArea();scroll.setWidgetResizable(True)
        content=QtWidgets.QWidget();content.setStyleSheet('QWidget {font-size:9pt;}');outer=QtWidgets.QVBoxLayout(content);outer.setContentsMargins(8,8,8,8);outer.setSpacing(4)
        form=QtWidgets.QFormLayout();form.setSpacing(4);form.setLabelAlignment(QtCore.Qt.AlignLeft)
        def button(action):
            b=QtWidgets.QToolButton();b.setDefaultAction(action);b.setToolButtonStyle(QtCore.Qt.ToolButtonTextBesideIcon);b.setSizePolicy(QtWidgets.QSizePolicy.Expanding,QtWidgets.QSizePolicy.Fixed);return b
        outer.addLayout(form)
        def combo(key,label,items):
            w=QtWidgets.QComboBox()
            for value in items:w.addItem(value,value)
            form.addRow(label,w);self._inline_controls[key]=w
            w.currentIndexChanged.connect(lambda index,k=key,control=w:self._inline_changed(k,control.itemData(index)));return w
        combo('extraction_mode_type',self._t('Molecular','分子类型'),['RNA','Glycan','Glyco-nucleoside'])
        self._inline_library=QtWidgets.QComboBox();self._inline_library.setMinimumWidth(0);self._inline_library.setSizePolicy(QtWidgets.QSizePolicy.Ignored,QtWidgets.QSizePolicy.Fixed);self._inline_library.activated.connect(self._inline_library_chosen)
        librow=QtWidgets.QWidget();lh=QtWidgets.QHBoxLayout(librow);lh.setContentsMargins(0,0,0,0);lh.addWidget(self._inline_library,1)
        add=QtWidgets.QToolButton();add.setText('+');add.setFixedWidth(26);add.setToolTip(self._t('Import custom library','导入自定义糖库'));add.clicked.connect(self._inline_library_add_clicked);self._inline_library_add=add;lh.addWidget(add)
        manage=QtWidgets.QToolButton();manage.setText('…');manage.setPopupMode(QtWidgets.QToolButton.InstantPopup);lm=QtWidgets.QMenu(manage)
        lm.addAction(self._t('Import library','导入库'),self._inline_import_library);lm.addAction(self._t('Edit / create library','编辑 / 新建库'),self._edit_library);lm.addAction(self._t('View library','查看库'),self._inline_view_library);manage.setMenu(lm);self._inline_library_manage=manage;lh.addWidget(manage);form.addRow(self._t('Library','糖库'),librow)
        self.mode.hide();self.mode=QtWidgets.QComboBox();self.mode.addItems(['DDA','DIA']);self.mode.setCurrentText(self.method.get('ms2_mode','DDA'));self.mode.currentIndexChanged.connect(lambda idx:(self._ms2_mode_changed(idx),self._sync_inline_settings()));form.addRow(self._t('Acquisition method','采集方法'),self.mode)
        def number(key,label,minimum,maximum,decimals=2,integer=False):
            w=QtWidgets.QSpinBox() if integer else QtWidgets.QDoubleSpinBox();w.setRange(minimum,maximum)
            if not integer:w.setDecimals(decimals)
            w.setKeyboardTracking(False);form.addRow(label,w);self._inline_controls[key]=w;w.valueChanged.connect(lambda value,k=key:self._inline_changed(k,value));return w
        number('ms1_mass_error_ppm',self._t('MS1 Tolerance (ppm)','MS1 容差 (ppm)'),.1,100)
        number('ms2_precursor_ppm',self._t('DDA precursor (ppm)','DDA 前体容差 (ppm)'),1,200)
        number('ms2_fragment_ppm',self._t('MS2 fragment (ppm)','MS2 碎片容差 (ppm)'),1,200)
        def section(en,zh):
            label=QtWidgets.QLabel(self._t(en,zh));label.setStyleSheet('background:#e7f0f8;padding:5px;font-weight:600');form.addRow(label)
        def check(key,en,zh):
            w=QtWidgets.QCheckBox(self._t(en,zh));form.addRow(w);self._inline_controls[key]=w;w.toggled.connect(lambda value,k=key:self._inline_changed(k,value))
        section('Extraction','提取设置');check('full_rt','Full RT range','全部 RT 范围')
        number('rt_min',self._t('RT start (min)','RT 起点 (min)'),0,10000,3);number('rt_max',self._t('RT end (min)','RT 终点 (min)'),0,10000,3)
        check('full_mz','Full m/z range','全部 m/z 范围');number('mz_min',self._t('m/z start','m/z 起点'),0,100000,4);number('mz_max',self._t('m/z end','m/z 终点'),0,100000,4)
        number('max_charge',self._t('Maximum charge','最大电荷态'),1,3,integer=True)
        number('spacing_tolerance_mz',self._t('Spacing tolerance (m/z)','峰间距容差 (m/z)'),0,1,5);number('spacing_tolerance_ppm',self._t('Spacing tolerance (ppm)','峰间距容差 (ppm)'),0,100)
        number('max_isotope',self._t('Maximum isotope (M+k)','最高同位素阶数 (M+k)'),2,32,integer=True)
        section('Peak filters','峰筛选');check('abs_height_enabled','Absolute height enabled','启用绝对峰高');number('min_height',self._t('Absolute height ≥','绝对峰高 ≥'),0,1e12,0)
        check('rel_height_enabled','Relative height enabled','启用相对峰高');number('relative_height_pct',self._t('Relative height ≥ (%)','相对峰高 ≥ (%)'),0,100)
        combo('score_operator',self._t('Score operator','评分条件'),['>','>=','<','<=','=']);number('score_threshold',self._t('Score threshold','评分阈值'),0,100,4)
        # RNA-specific controls, visible only while RNA mode is selected.
        self._rna_specific_rows=[]
        rna_label=QtWidgets.QLabel(self._t('RNA-specific settings','RNA 特有设置'))
        rna_label.setStyleSheet('background:#e7f0f8;padding:5px;font-weight:600')
        form.addRow(rna_label);self._rna_specific_rows.append(rna_label)
        rna_intensity=number('ms2_min_relative_intensity_pct',self._t('MS2 minimum relative intensity (%)','MS2 最低相对强度 (%)'),0,100)
        self._rna_specific_rows.append(rna_intensity)
        # The matching windows are acquisition-mode dependent, independent of RNA/Glycan.
        dda=number('dda_ms2_window_min',self._t('MS2 DDA ± (min)','MS2 DDA ± (min)'),.01,10)
        dia=number('dia_ms2_window_sec',self._t('MS2 DIA ± (s)','MS2 DIA ± (s)'),1,120,1)
        self._mode_specific_rows={'DDA':dda,'DIA':dia}
        section('ECC','ECC');check('extract_ecc','Extract ECC after detection','检测后提取 ECC')
        outer.addStretch()
        for i in range(form.rowCount()):
            item=form.itemAt(i,QtWidgets.QFormLayout.LabelRole)
            if item and isinstance(item.widget(),QtWidgets.QLabel):item.widget().setWordWrap(False);item.widget().setFixedWidth(185)
        self._inline_form=form
        scroll.setWidget(content);return scroll

    def _sync_inline_settings(self):
        if not hasattr(self,'_inline_controls'):return
        self._inline_updating=True
        try:
            for key in ('ms1_mass_error_ppm','ms2_precursor_ppm','ms2_fragment_ppm'):
                control=self._inline_controls[key]
                control.blockSignals(True)
                control.setMaximum(50 if self.method.get('extraction_mode_type')=='RNA' else (100 if key=='ms1_mass_error_ppm' else 200))
                control.blockSignals(False)
            self.mode.blockSignals(True);self.mode.setCurrentText(self.method.get('ms2_mode','DDA'));self.mode.blockSignals(False)
            self._inline_controls['ms2_min_relative_intensity_pct'].setMinimum(.1)
            for key,w in self._inline_controls.items():
                w.blockSignals(True);v=self.method.get(key)
                if key=='score_threshold':w.setDecimals(2 if self.method.get('extraction_mode_type','Glycan')=='Glycan' else 4)
                if isinstance(w,QtWidgets.QCheckBox):w.setChecked(bool(v))
                elif isinstance(w,QtWidgets.QComboBox):
                    idx=w.findData(v);w.setCurrentIndex(idx if idx>=0 else w.findText(str(v)))
                elif v is not None:w.setValue(v)
                w.blockSignals(False)
            for key in ['rt_min','rt_max']:self._inline_controls[key].setEnabled(not self.method.get('full_rt',True))
            for key in ['mz_min','mz_max']:self._inline_controls[key].setEnabled(not self.method.get('full_mz',True))
            self._inline_controls['min_height'].setEnabled(self.method.get('abs_height_enabled',False));self._inline_controls['relative_height_pct'].setEnabled(self.method.get('rel_height_enabled',False))
            self.method['ms2_min_relative_intensity_pct']=.1
            self._inline_controls['ms2_min_relative_intensity_pct'].setRange(.1,.1)
            self._inline_controls['ms2_min_relative_intensity_pct'].setValue(.1)
            rna=self.method.get('extraction_mode_type')=='RNA'
            if rna:self.method['ms2_min_relative_intensity_pct']=max(.1,float(self.method.get('ms2_min_relative_intensity_pct',.1)))
            self._inline_controls['ms2_min_relative_intensity_pct'].setMinimum(.1)

            form=self._inline_form
            form.setRowVisible(self._inline_controls['ms2_precursor_ppm'],self.method.get('ms2_mode')=='DDA')
            for widget in getattr(self,'_rna_specific_rows',[]):
                form.setRowVisible(widget,rna)
            form.setRowVisible(self._mode_specific_rows['DDA'],self.method.get('ms2_mode')=='DDA')
            form.setRowVisible(self._mode_specific_rows['DIA'],self.method.get('ms2_mode')=='DIA')
            self._sync_inline_library()
        finally:self._inline_updating=False

    def _sync_inline_library(self):
        if not hasattr(self,'_inline_library'):return
        w=self._inline_library;w.blockSignals(True);w.clear()
        if self.method.get('extraction_mode_type')=='RNA':
            stored=str(QtCore.QSettings('GlycanExtract','GlycanExtract').value('rna_custom_library','') or '')
            path=getattr(self,'_rna_input_library',None) or (stored if stored and Path(stored).is_file() else str(default_rna_library()))
            if Path(path).resolve()==(default_rna_library().parent/'RNA_Nucleoside.csv').resolve():
                path=str(default_rna_library())
            self._rna_input_library=path
            w.addItem('Nucleoside' if Path(path).resolve()==default_rna_library().resolve() else Path(path).name,path)
        elif self.method.get('extraction_mode_type')=='Glyco-nucleoside':
            from .glyconuc_library_editor import active_library_path
            path=getattr(self,'_glyconuc_input_library',None) or active_library_path()
            if path:self._glyconuc_input_library=path
            w.addItem(Path(path).name if path else self._t('Create five-column library…','新建五列复合分子库…'),path)
        else:
            for name,path in self._builtin_libraries().items():w.addItem(name,str(path))
            path=getattr(self,'current_library',None)
            if path:
                idx=next((i for i in range(w.count()) if Path(w.itemData(i)).resolve()==Path(path).resolve()),-1)
                if idx<0:w.addItem(Path(path).name,str(path));idx=w.count()-1
                w.setCurrentIndex(idx)
        w.blockSignals(False)

    def _inline_library_chosen(self,index):
        path=self._inline_library.itemData(index)
        if self.method.get('extraction_mode_type')=='RNA':self._rna_input_library=path
        elif self.method.get('extraction_mode_type')=='Glyco-nucleoside':
            if path:self._glyconuc_input_library=path
        elif path:
            source='builtin' if any(Path(path).resolve()==p.resolve() for p in self._builtin_libraries().values()) else 'external'
            try:self._set_library(path,source)
            except Exception as exc:QtWidgets.QMessageBox.critical(self,self._t('Library unavailable','糖库不可用'),str(exc));self._sync_inline_library()

    def _inline_import_library(self):
        if self.method.get('extraction_mode_type')=='Glyco-nucleoside':
            path,_=QtWidgets.QFileDialog.getOpenFileName(self,self._t('Glyco-nucleoside Input','Glyco-nucleoside 输入库'),'','CSV (*.csv)')
            if not path:return
            try:
                from glycanextract.core.glyco_nucleoside import load_library
                load_library(path)
            except Exception as exc:
                QtWidgets.QMessageBox.warning(self,self._t('Invalid Input','输入库无效'),str(exc));return
            self._glyconuc_input_library=path;self._sync_inline_library();return
        if self.method.get('extraction_mode_type')!='RNA':self._choose_library();return
        path,_=QtWidgets.QFileDialog.getOpenFileName(self,'RNA library','','CSV (*.csv)')
        if not path:return
        with open(path,encoding='utf-8-sig',newline='') as f:
            reader=csv.DictReader(f);required={'RNA Code','RNA Composition','RNA Subtype','RNA Formula','Neutral Mass','Product Formula','Product m/z'}
            if not required.issubset(set(reader.fieldnames or [])):
                QtWidgets.QMessageBox.warning(self,'RNA library','Seven RNA Input columns are required.');return
        self._rna_input_library=path;self._sync_inline_library()

    def _inline_library_add_clicked(self):
        if self.method.get('extraction_mode_type')=='Glyco-nucleoside':self._edit_library()
        else:self._inline_import_library()

    def _inline_changed(self,key,value):
        if self._inline_updating:return
        if key=='extraction_mode_type' and value!=self.method.get(key):
            old=self.method.get(key,'Glycan')
            self.method[old.lower()+'_ms2_min_relative_intensity_pct']=self.method.get('ms2_min_relative_intensity_pct',.1)
            self.method['ms2_min_relative_intensity_pct']=self.method.get(value.lower()+'_ms2_min_relative_intensity_pct',.1)
        self.method[key]=value
        if key in ('near_mass_ratio_auto','extraction_mode_type'):self._sync_inline_settings()
        if key in ('full_rt','full_mz'):
            prefix='rt' if key=='full_rt' else 'mz'
            for suffix in ('min','max'):self._inline_controls[prefix+'_'+suffix].setEnabled(not value)
        if key=='ms1_mass_error_ppm':self.method['ppm']=float(value)
        if key=='max_charge':self.method['charges']=list(range(1,int(value)+1))
        self._refresh_method_summary();self._sync_score_filter_widget()
        if key in ('score_threshold','score_operator','abs_height_enabled','min_height') and hasattr(self,'all_df'):self._queue_result_refresh()
        elif key.startswith('ms2_') or key in ('dda_ms2_window_min','dia_ms2_window_sec'):
            if self.ms2_scans is not None and hasattr(self,'all_df'):self._cache_ms2_statuses();self._refresh_result_view()

    def _inline_parameters_valid(self):
        m=self.method
        for enabled,lo,hi in [('full_rt','rt_min','rt_max'),('full_mz','mz_min','mz_max')]:
            if not m.get(enabled,True) and m[hi]<=m[lo]:
                QtWidgets.QMessageBox.warning(self,'Method',f'{hi} must be greater than {lo}.');return False
        if not m.get('near_mass_ratio_auto',True) and not 0<=m.get('near_mass_ratio_min',0)<m.get('near_mass_ratio_max',0):
            QtWidgets.QMessageBox.warning(self,'Method',self._t('M−1/M maximum must exceed minimum.','M−1/M 上限必须大于下限。'));return False
        return True

    def _draw_mirror_isotopes(self):
        plot=self.ms1_compare_plot;plot.clear()
        plot.getViewBox().setLimits(yMin=-100,yMax=100,minYRange=1.)
        plot.setLabel('left',self._t('Relative intensity','相对强度'),'%');plot.setLabel('bottom','m/z')
        if not hasattr(self,'df') or self.df.empty or not self.table.selectionModel().selectedRows():plot.setTitle('Select a compound');return
        r=self.df.iloc[self.table.selectionModel().selectedRows()[0].row()];ci=int(r.get('cache_index',0))
        if self.cache is None or f'spec_mz_{ci}' not in self.cache:plot.setTitle('Extract selected-page MS1 spectra first');return
        mz=np.asarray(self.cache[f'spec_mz_{ci}']);it=np.asarray(self.cache[f'spec_int_{ci}']);rt=float(self.cache[f'spec_rt_{ci}'][0])
        from glycanextract.core.pipeline import _theoretical_envelope,_formula_composition
        library=getattr(self,'_results_library',None) or self.current_library;formula=''
        if library and Path(library).is_file():
            with open(library,encoding='utf-8-sig',newline='') as f:
                for entry in csv.DictReader(f):
                    names={k.strip().casefold():v for k,v in entry.items() if k is not None}
                    code=names.get('glyco-nucleoside name',names.get('rna code',names.get('glycan code','')))
                    if str(code)==str(r.code):formula=names.get('formula',names.get('rna formula',names.get('glycan formula','')));break
        comp=_formula_composition(formula) if formula else None
        theory=_theoretical_envelope(str(r.get('library_name',r.code)),5,composition=comp)
        z=max(1,int(r.charge));targets=float(r.theoretical_mz)+np.arange(6)*1.00335483507/z
        values=np.zeros(6);observed=np.full(6,np.nan);ppm=float(self.method.get('ppm',10))
        for k,target in enumerate(targets):
            ix=np.where(abs(mz-target)<=target*ppm*1e-6)[0]
            if len(ix):j=ix[np.argmax(it[ix])];values[k]=it[j];observed[k]=mz[j]
        # Use the selected MS1 scan's base peak, exactly as the MS2 view does.
        scan_max=max(float(np.max(it)) if len(it) else 0.,1e-20)
        obs=values/scan_max*100;theory=theory/max(float(theory.max()),1e-20)*100
        plot.addItem(pg.InfiniteLine(0,angle=0,pen=pg.mkPen('#17212b',width=1)))
        inview=(mz>=targets[0]-.25/z)&(mz<=targets[-1]+.25/z)
        scale=scan_max
        plot.plot(np.repeat(mz[inview],3),np.column_stack([np.zeros(inview.sum()),np.clip(it[inview]/scale*100,0,110),np.zeros(inview.sum())]).ravel(),pen=pg.mkPen('#b7bfc8',width=1))
        for k,target in enumerate(targets):
            label='M' if k==0 else f'M+{k}'
            if np.isfinite(observed[k]):
                plot.plot([observed[k],observed[k]],[0,obs[k]],pen=pg.mkPen('#b32635',width=2));text=f'{label}\n{observed[k]:.5f}'
            else:text=f'{label}\nND'
            upper=pg.TextItem(text,color='#b32635',anchor=(.5,1));upper.setFont(QtGui.QFont('Arial',8));upper.setPos(target,min(max(obs[k]+8,30),55));plot.addItem(upper)
            plot.plot([target,target],[0,-theory[k]],pen=pg.mkPen('#2166ac',width=2),symbol='o',symbolSize=3)
            lower=pg.TextItem(f'{label}\n{target:.5f}',color='#2166ac',anchor=(.5,0));lower.setFont(QtGui.QFont('Arial',8));lower.setPos(target,max(min(-theory[k]-8,-30),-55));plot.addItem(lower)
        plot.setTitle(f'{r.code} | z={z} | {self._t("scan","扫描")} {rt:.4f} min | {self._t("Observed ↑ / Theoretical ↓","实测 ↑ / 理论 ↓")}')
        plot.setXRange(targets[0]-.35/z,targets[-1]+.35/z,padding=0);plot.setYRange(-100,100,padding=0)
        self._mirror_isotope_labels=['M','M+1','M+2','M+3','M+4','M+5']

    def _set_inline_busy(self,busy):
        for w in self._inline_controls.values():w.setEnabled(not busy)
        for name in ('table','result_filter','score_filter','score_operator','list_search','list_filter_button','batch_color_btn','ms2_load_btn','ms2_scan_select'):
            if hasattr(self,name):getattr(self,name).setEnabled(not busy)
        self._inline_library.setEnabled(not busy);self._inline_library_add.setEnabled(not busy);self._inline_library_manage.setEnabled(not busy);self._inline_export.setEnabled(not busy)
        if not busy:self._sync_inline_settings()

    def _inline_view_library(self):
        if self.method.get('extraction_mode_type')=='Glyco-nucleoside':
            self._edit_library();return
        if self.method.get('extraction_mode_type')!='RNA':self._show_library();return
        path=self._inline_library.currentData()
        with open(path,encoding='utf-8-sig',newline='') as f:
            reader=csv.DictReader(f);columns=reader.fieldnames or [];rows=list(reader)
        dialog=QtWidgets.QDialog(self);dialog.setWindowTitle('RNA Input — '+Path(path).name);dialog.resize(1000,600);layout=QtWidgets.QVBoxLayout(dialog)
        table=QtWidgets.QTableWidget(len(rows),len(columns));table.setHorizontalHeaderLabels(columns);table.setEditTriggers(QtWidgets.QAbstractItemView.NoEditTriggers)
        for i,row in enumerate(rows):
            for j,col in enumerate(columns):table.setItem(i,j,QtWidgets.QTableWidgetItem(row.get(col,'')))
        table.resizeColumnsToContents();layout.addWidget(table);dialog.exec()

    def _rna_display_fragments(self,scan,row):
        # Display the same RNA Product m/z and thresholds as the existing RNA matcher.
        from glycanextract.core.rna_mode import load_rna_product_library
        path=getattr(self,'_results_library',None) or getattr(self,'_rna_input_library',None)
        if not path:return []
        key=(str(path),Path(path).stat().st_mtime_ns)
        if getattr(self,'_rna_product_cache_key',None)!=key:
            self._rna_product_cache=load_rna_product_library(path);self._rna_product_cache_key=key
        if not len(scan.mz) or not len(scan.intensity):return []
        maximum=float(np.max(scan.intensity))
        if maximum<=0:return []
        from glycanextract.core.rna_mode import rna_relative_threshold
        ppm=float(self.method.get('ms2_fragment_ppm',20));relative=rna_relative_threshold(float(self.method.get('ms2_min_relative_intensity_pct',.1))/100)
        codes=str(row.get('rna_possible_codes',row.code)).split('/') if row.get('rna_assignment') in ('Ambiguous','Unresolved') else [str(row.code)]
        fragments=[];seen=set()
        for code in codes:
            entry=self._rna_product_cache.get(code)
            if not entry:continue
            product=float(entry['product_mz'])
            from glycanextract.core.rna_diagnostic_admission import qualified_measurement
            measured=qualified_measurement(scan,product,ppm,relative,float(self.method.get('ms2_precursor_ppm',20)),self.method.get('ms2_mode','DDA'))
            if not measured['qualified']:continue
            j=int(np.argmin(abs(scan.mz-measured['mz'])))
            if j in seen:continue
            seen.add(j)
            from glycanextract.core.rna_fragment_formula import deribosylated_formula
            formula=deribosylated_formula(str(row.get('rna_formula','')))
            label=f'RNA {code} - Ribose ({formula})' if formula else f'RNA {code} Product'
            fragments.append(dict(name=label,theoretical_mz=product,observed_mz=float(measured['mz']),intensity=float(scan.intensity[j]),relative_intensity=float(measured['relative_intensity']),mass_error_ppm=float(measured['error_ppm'])))
        return fragments

    def _draw_selected_peak_bounds(self,row):
        from .peak_display import feature_bounds
        for item in getattr(self,'_selected_boundary_items',[]):
            try:self.chrom.removeItem(item)
            except Exception:pass
        self._selected_boundary_items=[]
        start,end=feature_bounds(row)
        if not np.isfinite(start) or not np.isfinite(end) or end<=start:return
        self.chrom.setTitle(f'{self._t("Chromatogram","色谱图")} | {row.code} | z={int(row.charge)} | {self._t("scan","扫描")} {self._feature_display_rt(row):.4f} min')
