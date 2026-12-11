"""Confirmed desktop presentation. Native identification and quantitation stay intact."""
from pathlib import Path
from glycanextract.core.candidate_io import read_candidates
import numpy as np
import pandas as pd
import pyqtgraph as pg
from PySide6 import QtCore, QtGui, QtWidgets


def same_source_path(first,second):
    # QFileDialog uses forward slashes on Windows; pathlib resolves native
    # separators. Compare file identities consistently before accepting spectra.
    if not first or not second:return False
    import os
    def key(value):return os.path.normcase(str(Path(value).expanduser().resolve()))
    return key(first)==key(second)


def text_value(value):
    if value is None or (not isinstance(value,(list,dict,tuple)) and pd.isna(value)):return ''
    return str(value)


from .feature_table import FeatureTableWidget


class ValueFilterDialog(QtWidgets.QDialog):
    """Search changes visibility only; selection survives searches and Cancel."""
    def __init__(self,title,values,selected,parent=None,search_limits_selection=False):
        super().__init__(parent);self.setWindowTitle(title);self.resize(430,500)
        self.search_limits_selection=search_limits_selection
        layout=QtWidgets.QVBoxLayout(self);t=parent._t
        self.search=QtWidgets.QLineEdit();self.search.setPlaceholderText(t('Search actual values','搜索实际值'));layout.addWidget(self.search)
        buttons=QtWidgets.QHBoxLayout();self.all_button=QtWidgets.QPushButton(t('Select all','全选'));self.none_button=QtWidgets.QPushButton(t('Clear selection','取消全选'))
        buttons.addWidget(self.all_button);buttons.addWidget(self.none_button);layout.addLayout(buttons)
        self.values=QtWidgets.QListWidget();layout.addWidget(self.values)
        for value in dict.fromkeys(map(text_value,values)):
            label = f'{float(value):.2f}' if title == 'Glycan Score' and value else value
            item=QtWidgets.QListWidgetItem(label or t('(Blank)','（空白）'));item.setData(QtCore.Qt.UserRole,value);item.setFlags(item.flags()|QtCore.Qt.ItemIsUserCheckable);item.setCheckState(QtCore.Qt.Checked if selected is None or value in selected else QtCore.Qt.Unchecked);self.values.addItem(item)
        self.search.textChanged.connect(self._search)
        self.all_button.clicked.connect(lambda:self._select(QtCore.Qt.Checked));self.none_button.clicked.connect(lambda:self._select(QtCore.Qt.Unchecked))
        self.buttons=QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.Ok|QtWidgets.QDialogButtonBox.Cancel);self.buttons.button(QtWidgets.QDialogButtonBox.Ok).setText(t('Apply','应用'));self.buttons.button(QtWidgets.QDialogButtonBox.Cancel).setText(t('Cancel','取消'));self.buttons.accepted.connect(self.accept);self.buttons.rejected.connect(self.reject);layout.addWidget(self.buttons)
    def _search(self,query):
        for i in range(self.values.count()):
            item=self.values.item(i);item.setHidden(query.casefold() not in item.text().casefold())
    def _select(self,state):
        for i in range(self.values.count()):
            item=self.values.item(i)
            if not item.isHidden():item.setCheckState(state)
    def selected_values(self):
        return {self.values.item(i).data(QtCore.Qt.UserRole) for i in range(self.values.count()) if self.values.item(i).checkState()==QtCore.Qt.Checked and (not self.search_limits_selection or not self.values.item(i).isHidden())}


class DisplayRow(dict):
    def __getattr__(self,k):
        try:return self[k]
        except KeyError:raise AttributeError(k) from None

class ConfirmedGUIMixin:
    def _show_composition_heatmap(self):
        from .composition_heatmap import abundance_matrix,to_svg,export_heatmap
        try:
            matrix=abundance_matrix(self._export_source())
            if matrix.empty:raise ValueError('No positive Volume with a Composition is available.')
            svg=to_svg(matrix)
            self._visualization_dialog('Composition Abundance Heatmap',svg,
                'Composition_Abundance_Heatmap',lambda path:export_heatmap(matrix,path),matrix)
        except Exception as exc:
            QtWidgets.QMessageBox.warning(self,'Composition heatmap',str(exc))

    def _export_composition_matrix(self):
        from .composition_heatmap import abundance_matrix
        try:
            matrix=abundance_matrix(self._export_source())
            if matrix.empty:raise ValueError('No positive Volume with a Composition is available.')
            path,_=QtWidgets.QFileDialog.getSaveFileName(self,'Composition matrix','Composition_Abundance_Matrix.csv','CSV (*.csv)')
            # Preserve the existing matrix CSV schema, order and six-decimal writer.
            if path:matrix.round(6).to_csv(Path(path).with_suffix('.csv'),encoding='utf-8-sig',index_label='Composition')
        except Exception as exc:
            QtWidgets.QMessageBox.warning(self,'Composition matrix',str(exc))

    def _show_subtype_barplot(self):
        from .composition_barplot import read_abundance,to_svg,export_barplot,default_stem
        path,_=QtWidgets.QFileDialog.getOpenFileName(self,'Select existing Subtype Abundance CSV','','CSV (*.csv)')
        if not path:return
        try:
            table=read_abundance(path)
            self._visualization_abundance_csv=path
            self._sync_visualization_export_actions()
            self._visualization_dialog('Subtype Relative Abundance',to_svg(path),default_stem(path),
                lambda destination:export_barplot(path,destination))
        except Exception as exc:
            QtWidgets.QMessageBox.warning(self,'Subtype abundance',str(exc))

    def _sync_visualization_export_actions(self):
        # Before a CSV is chosen both entries allow selection; afterwards only
        # the matching single/multi-sample entry is enabled for that CSV.
        actions=getattr(self,'_subtype_export_actions',[])
        path=getattr(self,'_visualization_abundance_csv',None)
        count=None
        if path:
            try:
                from .composition_barplot import read_abundance
                count=len(read_abundance(path).columns)
            except (OSError,ValueError):pass
        for multi,action in actions:action.setEnabled(count is None or (count>1)==multi)

    def _visualization_dialog(self,title,svg,stem,export,matrix=None):
        from PySide6.QtSvgWidgets import QSvgWidget
        dialog=QtWidgets.QDialog(self);dialog.setWindowTitle(title);dialog.resize(1000,700)
        layout=QtWidgets.QVBoxLayout(dialog);scroll=QtWidgets.QScrollArea();scroll.setWidgetResizable(False)
        preview=QSvgWidget();preview.load(QtCore.QByteArray(svg.encode('utf-8')))
        preview.setFixedSize(preview.renderer().defaultSize())
        scroll.setWidget(preview);layout.addWidget(scroll)
        bar=QtWidgets.QHBoxLayout()
        def save(extension):
            name=stem+('_600dpi.tiff' if extension=='tiff' else '.svg')
            path,_=QtWidgets.QFileDialog.getSaveFileName(dialog,title,name,'TIFF (*.tiff *.tif)' if extension=='tiff' else 'SVG (*.svg)')
            if not path:return
            try:
                export(Path(path).with_suffix('.'+extension))
                self.statusBar().showMessage('Visualization exported: '+path)
            except Exception as exc:QtWidgets.QMessageBox.warning(dialog,'Visualization export',str(exc))
        for label,extension in [('Export SVG','svg'),('Export 600 DPI TIFF','tiff')]:
            button=QtWidgets.QPushButton(label);button.clicked.connect(lambda checked=False,ext=extension:save(ext));bar.addWidget(button)
        if matrix is not None:
            def save_matrix():
                path,_=QtWidgets.QFileDialog.getSaveFileName(dialog,'Composition matrix','Composition_Abundance_Matrix.csv','CSV (*.csv)')
                if path:
                    try:matrix.round(6).to_csv(Path(path).with_suffix('.csv'),encoding='utf-8-sig',index_label='Composition')
                    except Exception as exc:QtWidgets.QMessageBox.warning(dialog,'Matrix export',str(exc))
            button=QtWidgets.QPushButton('Export matrix CSV');button.clicked.connect(save_matrix);bar.addWidget(button)
        bar.addStretch();layout.addLayout(bar);dialog.exec()
    def _make_final(self,src,sample=None,library=None,include_unquantified=False):
        from .final_exports import build_final_table,build_rna_final_table,normalize_sample_name,FINAL_COLUMNS,RNA_FINAL_COLUMNS
        if self.method.get('extraction_mode_type')=='Glyco-nucleoside':
            from .glyconuc_exports import build_final
            lib=library or getattr(self,'_results_library',None) or getattr(self,'_glyconuc_input_library',None)
            sample=sample or normalize_sample_name(Path(self.current_mzml).stem if self.current_mzml else 'Sample')
            return build_final(src,sample,lib)
        if src.empty:
            source=getattr(self,'all_df',src)
            rna=(source.instrument_mode.eq('RNA').all() if not source.empty and 'instrument_mode' in source else self.method.get('extraction_mode_type')=='RNA')
            columns=list(RNA_FINAL_COLUMNS if rna else FINAL_COLUMNS)
            columns.extend(k for k in getattr(self,'_extra_columns',[]) if k not in columns)
            return pd.DataFrame(columns=columns)
        library=library or getattr(self,'_results_library',None) or self.current_library
        sample=sample or normalize_sample_name(Path(self.current_mzml).stem if self.current_mzml else 'Sample')
        if 'instrument_mode' in src and src.instrument_mode.eq('RNA').all():out=build_rna_final_table(src,sample,library)
        else:out=build_final_table(src,sample,library,self._ms2_status_for_row,self._ms2_status_detail,include_unquantified=include_unquantified)
        # Join by the immutable feature identifier, never row position after dedup.
        if len(out):
            lookup=src.drop_duplicates('feature_id').set_index('feature_id')
            for key in getattr(self,'_extra_columns',[]):
                if key in lookup:out[key]=out['Feature #'].map(lookup[key])
        return out

    def _filtered_results(self):
        pool=self._score_pool()
        for metric in ('height','volume','peak_area'):
            valid=pd.to_numeric(pool['_display_'+metric],errors='coerce').gt(0)
            if 'additional_request' in pool:valid|=pool.additional_request.fillna(False).astype(bool)
            pool=pool.loc[valid].copy()
        pool=self._filter_list_rows(pool)
        out=self._make_final(pool)
        self._template_columns=list(out.columns)
        for key,choices in getattr(self,'_column_filters',{}).items():
            if key in out:out=out.loc[out[key].map(text_value).isin(choices)]
        if out.empty:
            self._final_view=out.reset_index(drop=True)
            return pool.iloc[:0].copy()
        order=pool.drop_duplicates('feature_id').set_index('feature_id',drop=False)
        pool=order.loc[out['Feature #'].tolist()].reset_index(drop=True)
        # Rebuild percentages after every active filter, using only displayed rows.
        # The first final table already has the same rows and denominators when
        # no column filter is active. Avoid constructing 10,000+ rows twice.
        self._final_view=(self._make_final(pool) if getattr(self,'_column_filters',{}) else out).reset_index(drop=True)
        return pool

    def _simplified_results_df(self):
        if not hasattr(self,'all_df'):return pd.DataFrame()
        self._filtered_df=self._filtered_results()
        return self._final_view.copy()

    def _show_result_page(self):
        self._render_dataframe(self._filtered_df.reset_index(drop=True))

    def _append_visible_rows(self,*args):pass

    def _sort_results_column(self,column,order=None):
        """Sort table and its row-indexed data together, preserving peak identity."""
        if not len(self.df) or getattr(self,'_rendering_curves',False):return
        if column<0 or column>=self.table.columnCount():self._result_sort=None;return
        header=self.table.horizontalHeader()
        if order is None:
            old=getattr(self,'_result_sort',None)
            order=QtCore.Qt.DescendingOrder if old and old[0]==column and old[1]==QtCore.Qt.AscendingOrder else QtCore.Qt.AscendingOrder
        self._result_sort=(column,order)
        self.table.blockSignals(True);self.table.setUpdatesEnabled(False)
        try:
            ranked=sorted(range(len(self.df)),key=lambda i:self.table.item(i,column).data(QtCore.Qt.UserRole+1),reverse=order==QtCore.Qt.DescendingOrder)
            self.table.reorder(ranked);old_indices=ranked
            inverse={old:new for new,old in enumerate(old_indices)}
            self.df=self.df.iloc[old_indices].reset_index(drop=True)
            self._final_view=self._final_view.iloc[old_indices].reset_index(drop=True)
            self._filtered_df=self.df.copy()
            for name in ('curves','fills','labels','_display_rows'):
                values=getattr(self,name);setattr(self,name,[values[i] for i in old_indices])
            children=self.xicroot.takeChildren()
            self.xicroot.addChildren([children[i] for i in old_indices])
            self._plotted_rows={inverse[i] for i in self._plotted_rows}
            if self._plot_focus is not None:self._plot_focus={inverse[i] for i in self._plot_focus}
            self._overview_segments={inverse[i]:xy for i,xy in self._overview_segments.items()}
            self._overview_label_data=[(inverse[i],rt,height,code,color) for i,rt,height,code,color in getattr(self,'_overview_label_data',[])]
            for label in (*self.labels, *getattr(self,'_overview_labels',[])):
                if label is not None and label.row is not None:
                    label.row=inverse.get(label.row)
            header.setSortIndicatorShown(True);header.setSortIndicator(column,order)
        finally:
            self.table.setUpdatesEnabled(True);self.table.blockSignals(False)
        self._pinned_label_row=inverse.get(getattr(self,'_pinned_label_row',None))
        self._highlight_peak(self._pinned_label_row)
        self._label_signature=None;self._update_overview_labels()

    def _render_dataframe(self,df):
        df=df.loc[pd.to_numeric(df.get('_display_volume',df.volume),errors='coerce').gt(0)].copy() if not df.empty else df.copy()
        self._rendering_curves=True
        self.chrom.setUpdatesEnabled(False)
        self.chrom.enableAutoRange(x=False,y=False)
        self.df=df.reset_index(drop=True).copy();out=getattr(self,'_final_view',pd.DataFrame())
        if len(out)!=len(df):out=self._make_final(df,include_unquantified=True)
        self._final_view=out.reset_index(drop=True)
        from .trace_cache import TraceCache
        if self.cache is not None and not isinstance(self.cache,TraceCache):self.cache=TraceCache(self.cache)
        if getattr(self,'_display_cache_identity',None)!=id(self.cache):
            from .peak_layers import PeakPathCache
            self._display_trace_cache={};self._overview_path_cache=PeakPathCache();self._display_cache_identity=id(self.cache)
        self._display_rows=[DisplayRow(zip(self.df.columns,row)) for row in self.df.itertuples(index=False,name=None)]
        self._label_signature=None;self._highlight_curve=None
        self.table.blockSignals(True);self.table.setUpdatesEnabled(False)
        self.table.clearSelection()
        self.xic.clear();self.spec.clear();self.ms1_compare_plot.clear();self.ms1_compare_plot.setTitle('')
        self.ms2_plot.clear();self.ms2_plot.setTitle('');self.ms2_peak_table.setRowCount(0);self.ms2_scan_select.clear()
        self.table.setEditTriggers(QtWidgets.QAbstractItemView.NoEditTriggers)
        self.table.setColumnCount(len(out.columns)+2)
        self.table.setHorizontalHeaderLabels([self._t('Show','显示'),self._t('Color','颜色')]+list(out.columns))
        self.table.setRowCount(len(df));self.chrom.clear();self.xicroot.takeChildren()
        self.curves=[None]*len(df);self.fills=[None]*len(df);self.labels=[None]*len(df);self.label_levels=[]
        self._plotted_rows=set();self._plot_focus=None;self._overview_graphics=[];self._overview_segments={};self._overview_labels=[];self._overview_label_data=[];self._label_leaders=[]
        if not getattr(self,'_chrom_click_connected',False):
            self.chrom.scene().sigMouseClicked.connect(self._chromatogram_clicked)
            self._chrom_click_connected=True
        colors=[self.color_overrides.get(int(row.get('cache_index',i)),self._default_feature_color(row,int(row.get('cache_index',i)))) for i,row in enumerate(self._display_rows)]
        checked=[self._positive_volume(row) for row in self._display_rows]
        self.table.load_frame(out,colors,checked,[self._t('Show','显示'),self._t('Color','颜色')])
        # Count rows actually presented after Final and column filters.
        self.abundance_note.setText(self._t('Filtered peaks: ','筛选后峰数：')+f'{len(self.df):,}')
        children=[]
        for i,row in enumerate(self._display_rows):
            child=QtWidgets.QTreeWidgetItem([str(row.code)]);child.setCheckState(0,QtCore.Qt.Checked if checked[i] else QtCore.Qt.Unchecked);children.append(child)
        self.xicroot.addChildren(children)
        self.table.horizontalHeader().setSectionResizeMode(QtWidgets.QHeaderView.Interactive)
        for j in range(self.table.columnCount()):self.table.setColumnWidth(j,45 if j<2 else 125)
        self.table.horizontalHeader().setStretchLastSection(False)
        for j,key in enumerate(out.columns,2):self.table.setColumnHidden(j,key in getattr(self,'_hidden_columns',set()))
        self._rendering_curves=False
        self.chrom.enableAutoRange(x=True,y=False)
        self.chrom.setUpdatesEnabled(True)
        self.table.setUpdatesEnabled(True);self.table.blockSignals(False)
        if getattr(self,'_result_sort',None):self._sort_results_column(*self._result_sort)
        if len(df):
            # Details and zero-volume XICs require an explicit user selection.
            self._refresh_plot_scope()
        else:
            self.xic.clear();self.spec.clear()
            self.ms1_compare_plot.clear();self.ms1_compare_plot.setTitle('')
            self.ms2_plot.clear();self.ms2_plot.setTitle('');self.ms2_peak_table.setRowCount(0)
            self.ms2_scan_select.clear();self.chrom.setTitle('')
            self.xic.clear();self.spec.clear()
            self._fit_visible_chromatogram_y()

    @staticmethod
    def _positive_volume(row):
        value=pd.to_numeric(row.get('_display_volume',row.get('volume',0)),errors='coerce')
        return bool(pd.notna(value) and value>0)

    def _candidate_in_scope(self,row):
        return self._positive_volume(row)

    def _needed_plot_rows(self):
        if getattr(self,'_plot_focus',None) is not None:return set(self._plot_focus)
        if not len(self.df):return set()
        # The current filtered result set, not the visible rows of the table.
        return set(range(len(self.df)))

    def _drop_curve(self,i):
        if i not in self._plotted_rows:return
        if self.curves[i] is not None:
            for obj in [self.curves[i],self.labels[i],*self.fills[i]]:self.chrom.removeItem(obj)
        self.curves[i]=self.labels[i]=self.fills[i]=None;self._plotted_rows.remove(i)

    def _clear_overview(self):
        self._highlight_peak(None);self._pinned_label_row=None
        for obj in getattr(self,'_overview_graphics',[]):self.chrom.removeItem(obj)
        self._overview_graphics=[];self._overview_segments={}

    def _draw_overview(self,needed):
        """Batch independent native peak traces by color; never combine signals."""
        from .main_window import _lighten_color
        self._clear_overview()
        for i in set(self._plotted_rows):self._drop_curve(i)
        segments={};paint_segments=[]
        for i in sorted(needed):
            r=self._display_rows[i];ci=int(r.get('cache_index',i))
            if self.cache is None or f'rt_{ci}' not in self.cache or f'raw_{ci}' not in self.cache:continue
            x,y=self._display_trace(r,ci)
            if len(x)<2 or len(x)!=len(y) or not np.all(np.isfinite(x)) or not np.all(np.isfinite(y)) or not np.any(y>0):continue
            segments[i]=(x,y)
            color=self.table.item(i,1).data(QtCore.Qt.UserRole)
            source=self.cache.index.get(f'raw_{ci}')
            mode=r.get('instrument_mode',self.method.get('extraction_mode_type','Glycan'))
            if mode not in ('Glycan','RNA','Glyco-nucleoside'):mode=self.method.get('extraction_mode_type','Glycan')
            default=int(self.method.get('smooth_points',7)) if mode=='Glycan' else 7 if mode=='Glyco-nucleoside' else 0
            points=getattr(self,'_feature_smoothing',{}).get(ci,default)
            bounds=(r.get('rt'),r.get('quant_rt_start'),r.get('quant_rt_end'),
                    r.get('peak_start_rt'),r.get('peak_end_rt'))
            path_key=(id(source),ci,points,*((None if pd.isna(v) else v) for v in bounds),
                      bool(r.get('_final_boundary',False)))
            paint_segments.append((x,y,color,path_key))
        if paint_segments:
            from .peak_layers import PeakOverviewItem,PeakPathCache
            path_cache=getattr(self,'_overview_path_cache',None)
            if path_cache is None:self._overview_path_cache=path_cache=PeakPathCache()
            layer=PeakOverviewItem(paint_segments,float(self.display_options['line_width']),int(self.display_options['fill_alpha']) if self.display_options['fill'] else 0,path_cache)
            self.chrom.addItem(layer);self._overview_graphics.append(layer)
        self._overview_segments=segments;self._plotted_rows=set(segments)
        self._label_signature=None
        self._overview_label_data=sorted([(i,float(x[int(np.argmax(y))]),float(np.max(y)),str(self._display_rows[i].code),self.table.item(i,1).data(QtCore.Qt.UserRole)) for i,(x,y) in segments.items()],key=lambda v:v[2],reverse=True)
        # Reuse a small label pool for the currently zoomed time region.
        if not getattr(self,'_overview_zoom_connected',False):
            self.chrom.getViewBox().sigRangeChanged.connect(self._schedule_overview_labels)
            self._overview_zoom_connected=True
        self._overview_full_span=max((x[-1] for x,y in segments.values()),default=1)-min((x[0] for x,y in segments.values()),default=0)
        self._update_overview_labels()

    def _schedule_overview_labels(self,*args):
        if not getattr(self,'_label_update_pending',False):
            self._label_update_pending=True
            QtCore.QTimer.singleShot(40,self._update_overview_labels)

    def _update_overview_labels(self):
        from .display_labels import update_labels
        update_labels(self)

    def _chromatogram_clicked(self,event):
        if event.button()!=QtCore.Qt.LeftButton or event.isAccepted():
            return
        from .display_labels import select_at_scene_position
        select_at_scene_position(self,event.scenePos())

    def _select_feature_id(self,feature_id):
        if not hasattr(self,'df') or self.df.empty:
            return
        rows=np.flatnonzero(self.df.feature_id.to_numpy()==int(feature_id))
        if len(rows)!=1:
            return
        row=int(rows[0])
        self.table.selectRow(row)
        self.table.setCurrentCell(row,2)
        self.table.scrollTo(self.table.model().index(row,2),QtWidgets.QAbstractItemView.PositionAtCenter)
        # Selecting an already selected row does not emit selectionChanged.
        if not getattr(self,'_plot_focus',None) or row not in self._plot_focus:
            self._selected()
        self._pinned_label_row=row
        self._highlight_peak(row)

    def _highlight_peak(self,row=None):
        from .display_labels import highlight
        highlight(self,row)

    def _restack_selected(self):
        order=[]
        for i in getattr(self,'_plotted_rows',set()):
            curve=self.curves[i]
            if curve is None:continue
            _,y=curve.getData();order.append((float(np.max(y)),i))
        for rank,(_,i) in enumerate(sorted(order)):
            self.fills[i][0].setZValue(2*rank);self.curves[i].setZValue(2*rank+1);self.labels[i].setZValue(1000000)

    def _refresh_plot_scope(self):
        if getattr(self,'_rendering_curves',False) or not hasattr(self,'df'):return
        self.chrom.enableAutoRange(x=False,y=False)
        needed={i for i in self._needed_plot_rows() if i<len(self.df) and self.table.item(i,0).checkState()==QtCore.Qt.Checked}
        if getattr(self,'_plot_focus',None) is None:self._draw_overview(needed)
        else:
            self._clear_overview()
            for obj in getattr(self,'_overview_labels',[]):self.chrom.removeItem(obj)
            self._overview_labels=[]
            for i in set(self._plotted_rows)-needed:self._drop_curve(i)
            # Batched overview rows have no individual curve objects.
            self._plotted_rows={i for i in self._plotted_rows if self.curves[i] is not None}
            for i in sorted(needed):self._ensure_curve(i)
            self._restack_selected()
        self.chrom.enableAutoRange(x=True,y=False)
        self._fit_visible_chromatogram_y();self._update_overview_labels();self._schedule_visible_xics()

    def _display_trace(self,row,ci):
        mode=row.get('instrument_mode',self.method.get('extraction_mode_type','Glycan'))
        if mode not in ('Glycan','RNA','Glyco-nucleoside'):mode=self.method.get('extraction_mode_type','Glycan')
        if mode=='Glycan':
            for plot in (self.chrom,self.xic):
                if plot.getAxis('left').labelText in ('MS2 Volume','MS2 体积','MS1 + MS2 Intensity','MS1 + MS2 强度'):
                    plot.setLabel('left',self._t('Intensity','强度'))
            if self.cache is None or f'rt_{ci}' not in self.cache or f'raw_{ci}' not in self.cache:
                return super()._display_trace(row,ci)
            points=getattr(self,'_feature_smoothing',{}).get(int(ci),int(self.method.get('smooth_points',7)))
            source=getattr(self.cache,'index',{})
            key=('glycan_display_smoothing_v1',int(ci),id(self.cache),id(source.get(f'raw_{ci}',self.cache)),id(source.get(f'rt_{ci}',self.cache)),points,
                 row.get('rt'),row.get('quant_rt_start',0),row.get('quant_rt_end',0),row.get('peak_start_rt',0),row.get('peak_end_rt',0),bool(row.get('_final_boundary',False)))
            prepared=getattr(self,'_display_trace_cache',None)
            if prepared is None:self._display_trace_cache=prepared={}
            if key not in prepared:
                if hasattr(self.cache,'overview_smoothing_points') and self.cache.overview_smoothing_points(ci)==points:
                    overview=self.cache.overview(ci)
                    if overview is not None:
                        prepared[key]=overview
                        return overview
                from .peak_display import feature_bounds,smoothed_glycan_trace
                x=np.asarray(self.cache[f'rt_{ci}'],float);y=np.asarray(self.cache[f'raw_{ci}'],float)
                valid=np.isfinite(x)&np.isfinite(y);x=x[valid];y=np.maximum(y[valid],0.)
                start,end=feature_bounds(row)
                prepared[key]=smoothed_glycan_trace(x,y,start,end,row,points,self._feature_display_rt(row))
            # Ignore old unsmoothed overview caches. Overview, selected peaks,
            # and SVG all consume this same display-only curve.
            return prepared[key]
        if row.get('rna_quant_stage')=='after_ms2_assignment:MS2_DIA':
            self.chrom.setLabel('left',self._t('MS2 Volume','MS2 体积'))
            self.xic.setLabel('left',self._t('MS2 Volume','MS2 体积'))
        elif row.get('rna_quant_stage') in ('after_ms2_assignment:MS1+MS2_DIA',
                'after_ms2_assignment:MS2_quant_MS1+MS2_display_DIA',
                'after_ms2_assignment:MS1_quant_MS1+MS2_display_DDA'):
            self.chrom.setLabel('left',self._t('MS1 + MS2 Intensity','MS1 + MS2 强度'))
            self.xic.setLabel('left',self._t('MS1 + MS2 Intensity','MS1 + MS2 强度'))
        else:
            for plot in (self.chrom,self.xic):
                if plot.getAxis('left').labelText in ('MS2 Volume','MS2 体积','MS1 + MS2 Intensity','MS1 + MS2 强度'):
                    plot.setLabel('left',self._t('Intensity','强度'))
        points=getattr(self,'_feature_smoothing',{}).get(int(ci),7 if row.get('instrument_mode')=='Glyco-nucleoside' else 0)
        source=getattr(self.cache,'index',{})
        key=(int(ci),id(source.get(f'raw_{ci}',self.cache)),id(source.get(f'rt_{ci}',self.cache)),points,
             row.get('rt'),row.get('quant_rt_start',0),row.get('quant_rt_end',0),row.get('peak_start_rt',0),row.get('peak_end_rt',0))
        prepared=getattr(self,'_display_trace_cache',None)
        if prepared is None:self._display_trace_cache=prepared={}
        if key in prepared:return prepared[key]
        if points<3 and self._positive_volume(row) and hasattr(self.cache,'overview'):
            overview=self.cache.overview(ci)
            if overview is not None:
                prepared[key]=overview
                return overview
        if not self._positive_volume(row) and self.cache is not None and f'rt_{ci}' in self.cache:
            # Unquantified features show the measured raw trace, without peak clipping.
            x=np.asarray(self.cache[f'rt_{ci}'],float);y=np.asarray(self.cache[f'raw_{ci}'],float)
            valid=np.isfinite(x)&np.isfinite(y);return x[valid],y[valid]
        x,y=super()._display_trace(row,ci)
        if points>=3 and len(y)>=points:
            from scipy.signal import savgol_filter
            endpoints=y[[0,-1]].copy()
            y=np.clip(savgol_filter(y,points,min(2,points-1)),0,None)
            if row.get('instrument_mode')=='Glyco-nucleoside':y[[0,-1]]=endpoints
            else:y[0]=0;y[-1]=0
        from .peak_display import continuous_trace
        x,y=continuous_trace(x,y)
        if row.get('rna_quant_stage')=='after_ms2_assignment:MS2_DIA' and len(y):
            maximum=float(np.max(y));volume=float(row.get('volume',0.))
            if maximum>0 and np.isfinite(volume) and volume>0:
                y=y*(volume/maximum)
        prepared[key]=(x,y)
        return x,y

    def _result_context_menu(self,pos):
        row=self.table.rowAt(pos.y())
        if row<0:return
        self.table.selectRow(row);menu=QtWidgets.QMenu(self)
        menu.addAction(self._t('Feature color…','此峰颜色…'),lambda:self._edit_color(row,1))
        menu.addAction(self._t('Display smoothing…','此峰显示平滑…'),lambda:self._smooth_feature(row))
        menu.addAction(self._t('Show all columns','显示全部列'),self._show_all_columns)
        menu.addAction(self._t('Add / remove extra columns…','增删额外列…'),self._extra_columns_dialog)
        menu.exec(self.table.viewport().mapToGlobal(pos))

    def _smooth_feature(self,row):
        record=self.df.iloc[row];mode=record.get('instrument_mode',self.method.get('extraction_mode_type','Glycan'))
        if mode not in ('Glycan','RNA','Glyco-nucleoside'):mode=self.method.get('extraction_mode_type','Glycan')
        default=int(self.method.get('smooth_points',7)) if mode=='Glycan' else 7 if mode=='Glyco-nucleoside' else 0
        ci=int(record.get('cache_index',row));current=getattr(self,'_feature_smoothing',{}).get(ci,default)
        points,ok=QtWidgets.QInputDialog.getInt(self,self._t('Display smoothing','显示平滑'),self._t('0 = original; odd window size (3–31)','0 = 原始曲线；奇数窗口（3–31）'),current,0,31)
        if not ok:return
        if points>0:points=max(3,points if points%2 else points+1)
        self._feature_smoothing=getattr(self,'_feature_smoothing',{});self._feature_smoothing[ci]=points
        if row in self._plotted_rows and self.curves[row] is not None:self._drop_curve(row)
        self._plot_focus={row};self._refresh_plot_scope();self._selected()

    def _ensure_curve(self,i):
        if i in self._plotted_rows:return
        r=self.df.iloc[i];ci=int(r.get('cache_index',i))
        if not self._positive_volume(r):return
        if self.cache is None or f'rt_{ci}' not in self.cache or f'raw_{ci}' not in self.cache:return
        if len(self.cache[f'rt_{ci}'])!=len(self.cache[f'raw_{ci}']):return
        from .main_window import _lighten_color
        x,y=self._display_trace(r,ci)
        if len(x)<2 or len(x)!=len(y) or not np.all(np.isfinite(x)) or not np.all(np.isfinite(y)) or not np.any(y>0):return
        color=self.table.item(i,1).data(QtCore.Qt.UserRole)
        base=pg.PlotDataItem(x,np.zeros_like(y));ghost=pg.PlotDataItem(x,y,pen=None);self.chrom.addItem(base);self.chrom.addItem(ghost)
        q=_lighten_color(color,.60);fill=pg.PlotCurveItem(x,y,pen=None,fillLevel=0,brush=pg.mkBrush(q.red(),q.green(),q.blue(),int(self.display_options['fill_alpha']) if self.display_options['fill'] else 0));fill.setZValue(-5);self.chrom.addItem(fill)
        curve=self.chrom.plot(x,y,pen=pg.mkPen(color,width=float(self.display_options['line_width'])),autoDownsample=False);curve.setZValue(20)
        from .display_labels import PeakLabel
        label=PeakLabel(self);label.row=i;label.feature_id=int(r.feature_id);label.setText(str(r.code),color=color);label.setZValue(1000000);label.setPos(float(x[int(np.argmax(y))]),float(max(y,default=0))*1.08);self.chrom.addItem(label,ignoreBounds=True)
        self.curves[i]=curve;self.fills[i]=(fill,base,ghost);self.labels[i]=label;self._plotted_rows.add(i)
        visible=self.table.item(i,0).checkState()==QtCore.Qt.Checked
        for item in [curve,label,fill,base,ghost]:item.setVisible(visible)

    def _set_rows_visibility(self,rows,visible):
        rows=set(rows);scope=self._needed_plot_rows();overview=getattr(self,'_plot_focus',None) is None
        previous=self.table.blockSignals(True)
        for i in rows:
            if not 0<=i<len(self.df):continue
            self.table.item(i,0).setCheckState(QtCore.Qt.Checked if visible else QtCore.Qt.Unchecked)
            child=self.xicroot.child(i)
            if child:child.setCheckState(0,QtCore.Qt.Checked if visible else QtCore.Qt.Unchecked)

        self.table.blockSignals(previous)
        self._plot_focus=None if overview or len(rows)==len(self.df) else (scope|rows if visible else scope-rows)
        self._refresh_plot_scope()

    def _visibility_changed(self,item):
        if item.column()!=0:return
        rows={r.row() for r in self.table.selectionModel().selectedRows()}
        if item.row() not in rows:rows={item.row()}
        self._set_rows_visibility(rows,item.checkState()==QtCore.Qt.Checked)

    def _show_visibility_menu(self):
        menu=QtWidgets.QMenu(self)
        rows=[r.row() for r in self.table.selectionModel().selectedRows()]
        menu.addAction(self._t('Show selected peaks','显示选中峰'),lambda:self._set_rows_visibility(rows,True))
        menu.addAction(self._t('Hide selected peaks','隐藏选中峰'),lambda:self._set_rows_visibility(rows,False))
        menu.addAction(self._t('Show all peaks','显示全部峰'),lambda:self._set_rows_visibility(range(len(self.df)),True))
        menu.addAction(self._t('Hide all peaks','隐藏全部峰'),lambda:self._set_rows_visibility(range(len(self.df)),False))
        menu.exec(QtGui.QCursor.pos())

    def _focus_clicked_row(self,row,column):
        if column!=0:self._selected()

    def _schedule_visible_xics(self):
        if getattr(self,'_rendering_curves',False) or getattr(self,'_closing',False) or not getattr(self,'_analysis_config',None) or not self.method.get('extract_ecc',True):return
        missing=any(self.table.item(i,0).checkState()==QtCore.Qt.Checked and
                    (self.cache is None or f'rt_{int(self.df.iloc[i].get("cache_index",i))}' not in self.cache) for i in self._needed_plot_rows())
        if missing and not getattr(self,'_visible_xic_timer_pending',False):
            self._visible_xic_timer_pending=True
            QtCore.QTimer.singleShot(150,self._request_selected_xic)

    def _update_chromatogram_title(self):
        shown=sorted(getattr(self,'_plotted_rows',set()))
        if len(shown)==1:self._draw_selected_peak_bounds(self.df.iloc[shown[0]])
        elif shown:self.chrom.setTitle(self._t('Chromatogram | displayed peaks: ','色谱图 | 当前显示峰数：')+str(len(shown)))
        else:self.chrom.setTitle('')

    def _fit_visible_chromatogram_y(self):
        """Fit only displayed signal, excluding hidden traces and annotation bounds."""
        maximum=max((float(np.max(y)) for _,y in getattr(self,'_overview_segments',{}).values()),default=0.)
        for i in getattr(self,'_plotted_rows',set()):
            curve=self.curves[i]
            if curve is None or not curve.isVisible():continue
            _,values=curve.getData()
            if values is None:continue
            values=np.asarray(values,dtype=float)
            finite=values[np.isfinite(values)]
            if len(finite):maximum=max(maximum,float(finite.max()))
        self.chrom.enableAutoRange(axis='y',enable=False)
        self.chrom.setYRange(0.,maximum*1.12 if maximum>0 else 1.,padding=0.)
        self._update_chromatogram_title()

    def _apply_color_to_rows(self,rows,c):
        from .main_window import _lighten_color
        for i in rows:
            if i<0 or i>=len(self.df):continue
            ci=int(self.df.iloc[i].get('cache_index',i));self.color_overrides[ci]=c.name()
            self.table.item(i,1).setForeground(c);self.table.item(i,1).setData(QtCore.Qt.UserRole,c.name())
            if i in self._plotted_rows and self.curves[i] is not None:
                self.curves[i].setPen(pg.mkPen(c,width=float(self.display_options['line_width'])));self.labels[i].setColor(c);q=_lighten_color(c.name(),.60);self.fills[i][0].setBrush(pg.mkBrush(q.red(),q.green(),q.blue(),175))

        if getattr(self,'_overview_segments',{}) and not getattr(self,'_overview_color_pending',False):
            self._overview_color_pending=True
            QtCore.QTimer.singleShot(0,self._refresh_overview_colors)

    def _refresh_overview_colors(self):
        self._overview_color_pending=False
        if getattr(self,'_overview_segments',{}):self._refresh_plot_scope()

    def _selected(self):
        rows=self.table.selectionModel().selectedRows()
        if not rows or rows[0].row()>=len(self.df):return
        if not getattr(self,'_suspend_plot_focus',False):
            # A row selection is a focused view; Ctrl/Shift selections overlay those rows.
            # The Show checkboxes can still add/remove traces explicitly afterwards.
            selected={index.row() for index in rows}
            self.table.blockSignals(True)
            for i in range(len(self.df)):
                self.table.item(i,0).setCheckState(QtCore.Qt.Checked if i in selected else QtCore.Qt.Unchecked)
                child=self.xicroot.child(i)
                if child:child.setCheckState(0,QtCore.Qt.Checked if i in selected else QtCore.Qt.Unchecked)
            self.table.blockSignals(False)
            self._plot_focus=selected
            self._refresh_plot_scope()
        else:return
        super()._selected()
        self._update_chromatogram_title()
        r=self.df.iloc[rows[0].row()];ci=int(r.get('cache_index',0))
        if self.cache is None or f'rt_{ci}' not in self.cache:
            self.xic.clear();self.spec.clear()
            self.ms1_compare_plot.clear();self.ms1_compare_plot.setTitle(self._t('Loading selected MS1 spectrum…','正在加载选中峰的 MS1 谱图…'))
            if hasattr(self,'jobs') and not self.jobs.running and getattr(self,'_analysis_config',None) and self.method.get('extract_ecc',True):
                QtCore.QTimer.singleShot(100,self._request_selected_xic)

    def _request_selected_xic(self):
        self._visible_xic_timer_pending=False
        if getattr(self,'_rendering_curves',False) or getattr(self,'_closing',False) or self._loading_results or self.df.empty or not getattr(self,'_analysis_config',None):return
        if self.jobs.running:
            self._schedule_visible_xics();return
        missing=[int(self.df.iloc[i].get('cache_index',i)) for i in sorted(self._needed_plot_rows())
                 if self.table.item(i,0).checkState()==QtCore.Qt.Checked and
                 (self.cache is None or f'rt_{int(self.df.iloc[i].get("cache_index",i))}' not in self.cache)]
        if not missing:return
        cfg=dict(self._analysis_config,operation='xic',results_csv=self._last_result_path,indices=missing)
        self._pending_config=cfg;self._start_job(cfg)

    def _open_column_filter(self,pos):
        col=self.table.horizontalHeader().logicalIndexAt(pos)
        if col==0:self._show_visibility_menu();return
        if col<2:return
        key=self.table.horizontalHeaderItem(col).text();menu=QtWidgets.QMenu(self)
        menu.addAction(self._t('Filter values…','筛选值…'),lambda:self._filter_column_dialog(key))
        menu.addAction(self._t('Clear this filter','清除此列筛选'),lambda:self._set_column_filter(key,None))
        menu.addAction(self._t('Clear all filters','清除全部筛选'),self._clear_column_filters)
        menu.addSeparator();menu.addAction(self._t('Hide column','隐藏列'),lambda:self._hide_column(key));menu.addAction(self._t('Show all columns','显示全部列'),self._show_all_columns)
        menu.addAction(self._t('Add / remove extra columns…','增删额外列…'),self._extra_columns_dialog)
        menu.exec(self.table.horizontalHeader().mapToGlobal(pos))

    def _filter_column_dialog(self,key):
        out=self._make_final(self._score_pool())
        # Other column filters remain in effect, just like Excel.
        for other,choices in self._column_filters.items():
            if other!=key and other in out:out=out[out[other].map(text_value).isin(choices)]
        dialog=ValueFilterDialog(key,out[key].tolist(),self._column_filters.get(key),self,search_limits_selection=True)
        if dialog.exec()==QtWidgets.QDialog.Accepted:self._set_column_filter(key,dialog.selected_values())

    def _clear_column_filters(self):self._column_filters={};self._refresh_result_view()
    def _hide_column(self,key):
        self._hidden_columns=getattr(self,'_hidden_columns',set())|{key}
        for j in range(2,self.table.columnCount()):
            if self.table.horizontalHeaderItem(j).text()==key:self.table.setColumnHidden(j,True)
    def _show_all_columns(self):
        self._hidden_columns=set()
        for j in range(self.table.columnCount()):self.table.setColumnHidden(j,False)
    def _extra_columns_dialog(self):
        if not hasattr(self,'all_df'):return
        from .final_exports import FINAL_COLUMNS,RNA_FINAL_COLUMNS
        values=[k for k in self.all_df if k not in FINAL_COLUMNS and k not in RNA_FINAL_COLUMNS]
        dialog=ValueFilterDialog(self._t('Extra result columns','额外结果列'),values,set(getattr(self,'_extra_columns',[])),self)
        if dialog.exec()==QtWidgets.QDialog.Accepted:
            chosen=dialog.selected_values();self._extra_columns=[k for k in values if k in chosen]
            self._column_filters={k:v for k,v in self._column_filters.items() if k in self._extra_columns or k in FINAL_COLUMNS or k in RNA_FINAL_COLUMNS};self._refresh_result_view()

    def _choose_export_columns(self,out):
        # Keep the complete native template selected by default.  The isotope
        # score is the final component immediately after the total mode score;
        # make that row visible on opening so it cannot be mistaken as absent.
        dialog=ValueFilterDialog(
            self._t('Choose export columns (template order)','选择导出列（按模板顺序）'),
            list(out.columns),set(out.columns),self)
        dialog.resize(500,590)
        if 'Isotope Distribution Score' in out.columns:
            for i in range(dialog.values.count()):
                item=dialog.values.item(i)
                if item.data(QtCore.Qt.UserRole)=='Isotope Distribution Score':
                    dialog.values.scrollToItem(item)
                    break
        if dialog.exec()!=QtWidgets.QDialog.Accepted:return None
        chosen=dialog.selected_values();cols=[k for k in out.columns if k in chosen]
        if not cols:
            QtWidgets.QMessageBox.information(self,self._t('Export','导出'),self._t('Choose at least one column.','请至少选择一列。'));return None
        return cols

    def _export_results_csv(self):self._export_confirmed('csv')
    def _export_results_xlsx(self):self._export_confirmed('xlsx')
    def _export_confirmed(self,kind):
        out=self._export_source()
        if out.empty:
            QtWidgets.QMessageBox.information(self,self._t('Export','导出'),self._t('No analysis results are available.','当前没有分析结果。'));return
        from .score_selection import verify_scores
        score_column='MS1 Score' if 'MS1 Score' in out else 'RNA Score' if 'RNA Score' in out else 'Glycan Score'
        verify_scores(out.loc[out.get('Detection Status',pd.Series('',index=out.index)).fillna('').eq(''),score_column],
                      self.score_filter.value(),self.method.get('score_operator','>'),glycan=score_column=='Glycan Score')
        cols=self._choose_export_columns(out)
        if cols is None:return
        path,_=QtWidgets.QFileDialog.getSaveFileName(self,self._t('Export results','导出结果'),'GlycoRNA-EX_Final.'+kind,'Excel (*.xlsx)' if kind=='xlsx' else 'CSV (*.csv)')
        if not path:return
        if Path(path).suffix.lower()!='.'+kind:path+='.'+kind
        from .final_exports import summarize_abundance,write_abundance_csv,write_final_csv
        library=getattr(self,'_batch_library',None) if self._batch_result else getattr(self,'_results_library',None) or self.current_library
        # Abundance always uses the complete native table, regardless of chosen
        # export columns or visually hidden columns.
        abundance=self._abundance_for_export(out,library)
        if kind=='csv':
            chosen=out.loc[:,cols].copy()
            for key in ['RNA Score','Glycan Score','MS1 Score','Isotope Distribution Score']:
                if key in chosen:chosen[key]=pd.to_numeric(chosen[key],errors='coerce').map(lambda v:f'{v:.2f}' if pd.notna(v) else '')
            chosen.to_csv(path,index=False,encoding='utf-8-sig')
        else:
            with pd.ExcelWriter(path,engine='openpyxl') as writer:
                out.loc[:,cols].to_excel(writer,sheet_name='Results',index=False);abundance.to_excel(writer,sheet_name='Abundance',index=False)
                for sheet in writer.book:
                    sheet.freeze_panes='A2';sheet.auto_filter.ref=sheet.dimensions
                result_sheet=writer.book['Results']
                for col_index,name in enumerate(cols,1):
                    if name in ('RNA Score','Glycan Score','MS1 Score','Isotope Distribution Score'):
                        for row_index in range(2,result_sheet.max_row+1):
                            result_sheet.cell(row=row_index,column=col_index).number_format='0.00'
        apath=str(Path(path).with_name(Path(path).stem+'_Abundance.csv'))
        if self.method.get('extraction_mode_type')=='Glyco-nucleoside':
            abundance.to_csv(apath,index=False,encoding='utf-8-sig')
        else:write_abundance_csv(abundance,apath)
        self.statusBar().showMessage(self._t('Results and abundance exported: ','结果及丰度已导出：')+str(path))

    def _export_source(self,apply_column_filters=True):
        if not self._batch_result:
            self._filtered_results()
            return self._final_view.copy()
        frames=[]
        for record in self._batch_result['records']:
            mode=self._batch_method.get('extraction_mode_type','Glycan')
            src=read_candidates(record['csv'],mode)
            from .score_selection import score_mask
            selected=score_mask(src.score,self.score_filter.value(),self.method.get('score_operator','>'),glycan=mode=='Glycan')
            if 'additional_request' in src:selected|=src.additional_request.fillna(False).astype(bool)
            src=self._height_filtered_pool(src.loc[selected].copy())
            for metric in ('height','volume','peak_area'):
                src['_display_'+metric]=self._metric_values(src,metric)
                valid=src['_display_'+metric].gt(0)
                if 'additional_request' in src:valid|=src.additional_request.fillna(False).astype(bool)
                src=src.loc[valid].copy()
            if src.empty:continue
            for metric in ('height','volume','peak_area'):
                values=src['_display_'+metric];total=float(values.sum())
                src[metric+'_abundance_pct']=values/total*100 if total>0 else np.nan
            src=self._filter_list_rows(src)
            table=self._make_final(src,record['sample'],self._batch_library)
            for key,choices in (self._column_filters.items() if apply_column_filters else []):
                if key in table:table=table[table[key].map(text_value).isin(choices)]
            if table.empty:continue
            src=src.drop_duplicates('feature_id').set_index('feature_id',drop=False).loc[table['Feature #'].tolist()].reset_index(drop=True)
            frames.append(self._make_final(src,record['sample'],self._batch_library))
        return pd.concat(frames,ignore_index=True) if frames else pd.DataFrame()

    def _abundance_for_export(self,out,library):
        if self.method.get('extraction_mode_type')=='Glyco-nucleoside':
            from .glyconuc_exports import abundance
            return abundance(out)
        from .final_exports import summarize_abundance
        return summarize_abundance(out,library)

    def _export_abundance_csv(self):
        out=self._export_source()
        if out.empty:return
        path,_=QtWidgets.QFileDialog.getSaveFileName(self,self._t('Export abundance','导出丰度'),'GlycoRNA-EX_Abundance.csv','CSV (*.csv)')
        if path:
            from .final_exports import summarize_abundance,write_abundance_csv
            library=self._batch_library if self._batch_result else getattr(self,'_results_library',None) or self.current_library
            if self.method.get('extraction_mode_type')=='Glyco-nucleoside':
                self._abundance_for_export(out,library).to_csv(path,index=False,encoding='utf-8-sig')
            else:write_abundance_csv(self._abundance_for_export(out,library),path)

    def _export_skyline(self):
        native=self._export_source()
        if native.empty:
            QtWidgets.QMessageBox.information(self,self._t('Export','导出'),
                self._t('No analysis results are available.','当前没有分析结果。'))
            return
        from .skyline_exports import build_skyline_table
        try:table=build_skyline_table(native)
        except ValueError as exc:
            QtWidgets.QMessageBox.warning(self,self._t('Skyline export','Skyline 导出'),str(exc))
            return
        if table.empty:
            QtWidgets.QMessageBox.information(self,self._t('Skyline export','Skyline 导出'),
                self._t('No detected targets are available.','当前没有可导出的已检出目标。'))
            return
        path,_=QtWidgets.QFileDialog.getSaveFileName(self,self._t('Export Skyline format','导出 Skyline 格式'),
                  'GlycoRNA-MF_Skyline.csv','CSV (*.csv)')
        if not path:return
        if Path(path).suffix.lower()!='.csv':path+='.csv'
        try:table.to_csv(path,index=False,encoding='utf-8-sig',float_format='%.10g')
        except Exception as exc:
            QtWidgets.QMessageBox.warning(self,self._t('Skyline export','Skyline 导出'),str(exc))

    def _export_glyconuc_exchange(self,kind):
        if self.method.get('extraction_mode_type')!='Glyco-nucleoside':
            QtWidgets.QMessageBox.information(self,self._t('Export format','导出格式'),
                self._t('Select Glyco-nucleoside mode first.','请先选择 Glyco-nucleoside 模式。'))
            return
        native=self._export_source()
        if native.empty:return
        from .glyconuc_exports import exchange
        title='GlycanDIA' if kind=='glycandia' else 'NuMoFinder'
        path,_=QtWidgets.QFileDialog.getSaveFileName(self,self._t('Export '+title,'导出 '+title),
                  'Glyco-nucleoside_'+title+'.csv','CSV (*.csv)')
        if path:exchange(native,kind).to_csv(path,index=False,encoding='utf-8-sig')

    def _run_input_queue(self):
        # Commit spin-box editor text before copying settings into the job.
        # With keyboardTracking=False, visible '30' can still have value 20.
        # Commit atomically: valueChanged otherwise refreshes the form and
        # overwrites other pending editors (including MS2 windows and mode).
        acquisition=self.mode.currentText().strip().upper()
        focused=QtWidgets.QApplication.focusWidget()
        table_score=getattr(self,'score_filter',None)
        table_score_active=(table_score is not None and focused is not None and
                            (focused is table_score or table_score.isAncestorOf(focused)))
        if table_score_active:
            blocked=table_score.blockSignals(True)
            try:table_score.interpretText();table_score_value=table_score.value()
            finally:table_score.blockSignals(blocked)
        pending={}
        for key,control in list(getattr(self,'_inline_controls',{}).items()):
            if hasattr(control,'interpretText') and hasattr(control,'value'):
                blocked=control.blockSignals(True)
                try:
                    control.interpretText()
                    pending[key]=control.value()
                finally:control.blockSignals(blocked)
        if table_score_active:pending['score_threshold']=table_score_value
        self.method.update(pending)
        self.method['ms2_mode']=acquisition
        self.method['charges']=list(range(1,int(self.method['max_charge'])+1))
        self.method['ppm']=float(self.method['ms1_mass_error_ppm'])
        self.method['extract_ms2_evidence']=True
        self._sync_score_filter_widget()
        self._refresh_method_summary()
        self._column_filters={};self._extra_columns=[]
        return super()._run_input_queue()

    def _set_inline_busy(self,busy):
        super()._set_inline_busy(busy)
        if hasattr(self,'_import_button'):self._import_button.setEnabled(not busy)

    def _apply_single_result(self,result):
        if result['operation']=='xic':
            from .trace_cache import TraceCache
            if not isinstance(self.cache,TraceCache):self.cache=TraceCache(self.cache)
            self.cache.append(result['cache'])
            self._last_xic_cache=result['cache']
            self._refresh_plot_scope()
            # Refresh only explicitly selected detail panes; never rebuild the table.
            if self.table.selectionModel().selectedRows():super()._selected()
            return
        self._column_filters={};self._extra_columns=[]
        super()._apply_single_result(result)

    def _autoload_ms2_once(self):
        if not self.current_mzml or not hasattr(self,'all_df') or self.all_df.empty:return
        self._load_ms2_from_source()

    def _load_ms2_from_source(self):
        from .spectrum_store import SpectrumLoader
        if not self.current_mzml:return
        from glycanextract.core.input_formats import validate_mzml_path
        try:source=str(validate_mzml_path(self.current_mzml))
        except (ValueError,OSError) as exc:
            QtWidgets.QMessageBox.warning(self,self._t('Invalid input','输入文件无效'),str(exc));return
        signature=(Path(source).stat().st_mtime_ns,Path(source).stat().st_size)
        cached=getattr(self,'_display_store_cache',None)
        if cached and cached[:2]==(source,signature):
            self.ms2_scans=cached[2];self.ms2_loaded_path=source;self._cache_ms2_statuses();self._refresh_result_view();self._update_ms2_for_feature();return
        previous=getattr(self,'_spectrum_loader',None)
        if previous is not None and previous.isRunning():
            if getattr(self,'_spectrum_source',None)==source:return
            previous.requestInterruption()
        self._spectrum_source=source;self.ms2_scans=None
        thread=SpectrumLoader(source,self);self._spectrum_loader=thread;self._load_threads.append(thread)
        def ready(store):
            if same_source_path(self.current_mzml,source):
                self._display_store_cache=(source,signature,store);self.ms2_scans=store;self.ms2_loaded_path=source;self._cache_ms2_statuses();self._refresh_result_view();self._update_ms2_for_feature()
        def failed(message):
            if same_source_path(self.current_mzml,source):self._spectrum_source=None;self.statusBar().showMessage(message)
        thread.ready.connect(ready);thread.failed.connect(failed)
        thread.progress.connect(lambda count:self.statusBar().showMessage(self._t('Loading source MS2 scans: ','正在加载原始 MS2 扫描：')+f'{count:,}') if same_source_path(self.current_mzml,source) else None)
        self.statusBar().showMessage(self._t('Loading source MS2 spectra in background…','正在后台加载原始 MS2 谱图…'))
        def cleanup():
            if thread in self._load_threads:self._load_threads.remove(thread)
            if getattr(self,'_spectrum_loader',None) is thread:self._spectrum_loader=None
            thread.deleteLater()
        thread.finished.connect(cleanup);thread.start()

    def _cache_ms2_statuses(self):
        # Display changes never reassign RNA or recompute quantitation.
        self._ms2_display_cache={};self._ms2_cache_ready=self.ms2_scans is not None
        frame=getattr(self,'all_df',None)
        if self.ms2_scans is None or frame is None or frame.empty:return
        mode=self.method.get('extraction_mode_type','Glycan')
        if 'instrument_mode' in frame:
            values=frame.instrument_mode.dropna().unique()
            if len(values)==1:mode=values[0]
        if mode!='Glycan':return
        # Reuse the analysis matcher and update only MS2 annotation columns.
        # The disk-backed store implements for_feature and need not be iterated.
        from glycanextract.core.diagnostics import MS2Index,annotate_features
        scans=self.ms2_scans
        if not hasattr(scans,'for_feature'):scans=MS2Index(scans)
        self.all_df=annotate_features(frame,scans,self.method,
            display_cache=self._ms2_display_cache,
            library_path=getattr(self,'_results_library',None) or self.current_library)

    def _update_ms2_for_feature(self):
        if self.ms2_scans is not None and not self.df.empty and self.table.selectionModel().selectedRows():
            row=self.df.iloc[self.table.selectionModel().selectedRows()[0].row()];key=self._row_key(row)
            if key not in self._ms2_display_cache:
                from glycanextract.core.ms2 import match_feature
                matches=match_feature(self.ms2_scans,self._feature_display_rt(row),float(row.get('theoretical_mz',row.observed_mz)) if row.get('instrument_mode')=='RNA' else float(row.observed_mz),mode=self.method.get('ms2_mode','DDA'),dda_minutes=float(self.method.get('dda_ms2_window_min',1)),dia_seconds=float(self.method.get('dia_ms2_window_sec',10)),precursor_ppm=float(self.method.get('ms2_precursor_ppm',20)),fragment_ppm=float(self.method.get('ms2_fragment_ppm',20)),min_relative_intensity=float(self.method.get('ms2_min_relative_intensity_pct',.1))/100)
                if row.get('instrument_mode')=='RNA':
                    from glycanextract.core.rna_mode import select_rna_ms2
                    selected=select_rna_ms2(self.ms2_scans,self._feature_display_rt(row),float(row.theoretical_mz),int(row.charge),self.method.get('ms2_mode','DDA'),float(self.method.get('dda_ms2_window_min',1)),float(self.method.get('dia_ms2_window_sec',10)),float(self.method.get('ms2_precursor_ppm',20)),float(row.rna_product_theoretical_mz),float(self.method.get('ms2_fragment_ppm',20)))
                    matches=[dict(scan=m['scan'],rt_delta_seconds=abs(m['scan'].rt-self._feature_display_rt(row))*60,precursor_mass_error_ppm=None,fragments=[]) for m in selected]
                    recorded=text_value(row.get('rna_ms2_selected_scan_id'))
                    if recorded and hasattr(self.ms2_scans,'by_id'):
                        source_scan=self.ms2_scans.by_id(recorded)
                        if source_scan:
                            from glycanextract.core.rna_diagnostic_admission import qualified_measurement
                            scan=source_scan[0]
                            if qualified_measurement(scan,float(row.rna_product_theoretical_mz),float(self.method.get('ms2_fragment_ppm',20)),.001,float(self.method.get('ms2_precursor_ppm',20)),self.method.get('ms2_mode','DDA'))['qualified']:
                                matches=[dict(scan=scan,rt_delta_seconds=abs(scan.rt-self._feature_display_rt(row))*60,precursor_mass_error_ppm=None,fragments=[])]
                    matches=matches[:1]
                    for item in matches:item['fragments']=self._rna_display_fragments(item['scan'],row);item['rna_evidence']=True
                elif row.get('instrument_mode')=='Glyco-nucleoside':
                    from glycanextract.core.glyco_nucleoside import load_library
                    from glycanextract.core.glyconuc_attribution import display_record
                    matches=[]
                    library=getattr(self,'_glyconuc_input_library',None) or getattr(self,'_results_library',None)
                    recorded=text_value(row.get('glyconuc_scan_id'))
                    if library and recorded and hasattr(self.ms2_scans,'by_id'):
                        entry=next((x for x in load_library(library) if x['name']==str(row.code)),None)
                        source=self.ms2_scans.by_id(recorded)
                        if entry is not None and source:
                            matches=display_record(row,source[0],entry,self.method)

                else:
                    from glycanextract.core.diagnostics import library_compositions,composition_counts,_allowed_fragments
                    library=getattr(self,'_results_library',None) or self.current_library
                    identity=library_compositions(library).get(str(row.code).replace('_',''))
                    if identity is None:identity=composition_counts(row.get('glycan_composition',''))
                    for item in matches:item['fragments']=_allowed_fragments(item['fragments'],identity)
                self._ms2_display_cache[key]=matches
        return super()._update_ms2_for_feature()

    def closeEvent(self,event):
        super().closeEvent(event)
        if event.isAccepted():
            store=getattr(self,'ms2_scans',None)
            if hasattr(store,'close'):store.close()
            cached=getattr(self,'_display_store_cache',None)
            if cached and hasattr(cached[2],'close'):cached[2].close()

    def _load_category_colors(self):
        if hasattr(self,'_category_colors'):return
        import json
        raw=QtCore.QSettings('GlycanExtract','GlycanExtract').value('category_colors','{}')
        try:colors=json.loads(str(raw))
        except (ValueError,TypeError):colors={}
        self._category_colors={mode:{k:v for k,v in colors.get(mode,{}).items() if QtGui.QColor(v).isValid()} for mode in ('Glycan','RNA')}

    def _default_feature_color(self,row,index):
        from .subtype_colors import default_subtype_color,PALETTE
        self._load_category_colors()
        default=default_subtype_color(row,getattr(self,'_results_library',None) or self.current_library)
        mode='RNA' if str(row.get('instrument_mode','')).upper()=='RNA' else 'Glycan'
        key=next((k for k,v in PALETTE.items() if v==default),None)
        return self._category_colors[mode].get(key,default) if key else self._feature_color(index)

    def _batch_edit_color(self):
        from .subtype_colors import PALETTE
        self._load_category_colors()
        staged={mode:dict(values) for mode,values in self._category_colors.items()}
        dialog=QtWidgets.QDialog(self);dialog.setWindowTitle(self._t('Category and feature colors','类别与逐峰颜色设置'));dialog.resize(560,410)
        layout=QtWidgets.QVBoxLayout(dialog);tabs=QtWidgets.QTabWidget();layout.addWidget(tabs)
        groups={'Glycan': [('High-mannose (HM)','red'),('Fucosylated (F)','green'),('Sialylated (S)','purple'),('Fucosylated & Sialylated (FS)','blue'),('Undecorated (Un)','orange')], 'RNA':[(k,v) for k,v in [('A','red'),('U','green'),('C','purple'),('G','blue'),('Y','orange')]]}
        color_buttons={}
        def paint(button,color):
            button.setText(color.upper());button.setStyleSheet(f'background:{color};color:{"#000000" if QtGui.QColor(color).lightness()>128 else "#ffffff"};padding:6px')
        for mode,rows in groups.items():
            page=QtWidgets.QWidget();form=QtWidgets.QFormLayout(page);tabs.addTab(page,mode)
            for label,key in rows:
                button=QtWidgets.QPushButton();color_buttons[mode,key]=button;paint(button,staged[mode].get(key,PALETTE[key]));form.addRow(label,button)
                def choose(_,m=mode,k=key,b=button):
                    color=QtWidgets.QColorDialog.getColor(QtGui.QColor(staged[m].get(k,PALETTE[k])),dialog,self._t('Choose category color','选择类别颜色'))
                    if color.isValid():staged[m][k]=color.name();paint(b,color.name())
                button.clicked.connect(choose)
        tabs.setCurrentIndex(1 if self.method.get('extraction_mode_type')=='RNA' else 0)
        reset=QtWidgets.QPushButton(self._t('Restore default five colors','恢复默认五色'))
        def defaults():
            for mode in staged:staged[mode]={}
            for (mode,key),button in color_buttons.items():paint(button,PALETTE[key])
        reset.clicked.connect(defaults);layout.addWidget(reset)
        per_feature=QtWidgets.QPushButton(self._t('Individual / batch feature colors…','逐峰 / 批量颜色设置…'));layout.addWidget(per_feature)
        next_dialog={'open':False}
        def individual():next_dialog['open']=True;dialog.reject()
        per_feature.clicked.connect(individual)
        buttons=QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.Ok|QtWidgets.QDialogButtonBox.Cancel);buttons.button(QtWidgets.QDialogButtonBox.Ok).setText(self._t('Apply','应用'));buttons.button(QtWidgets.QDialogButtonBox.Cancel).setText(self._t('Cancel','取消'));buttons.accepted.connect(dialog.accept);buttons.rejected.connect(dialog.reject);layout.addWidget(buttons)
        if dialog.exec()==QtWidgets.QDialog.Accepted:
            import json
            self._category_colors=staged;QtCore.QSettings('GlycanExtract','GlycanExtract').setValue('category_colors',json.dumps(staged))
            if hasattr(self,'all_df'):self._refresh_result_view()
        if next_dialog['open']:super()._batch_edit_color()
