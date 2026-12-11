"""Score-pool abundances and independent list filters."""
import numpy as np
import pandas as pd
from PySide6 import QtWidgets

class ResultFilteringMixin:
    def _add_list_filter_controls(self, layout):
        self.list_rules=[]
        row=QtWidgets.QHBoxLayout();self.list_search=QtWidgets.QLineEdit();self.list_search.setPlaceholderText(self._t('Search glycan / composition','搜索糖型 / 糖组成'));self.list_search.textChanged.connect(self._refresh_result_view);row.addWidget(self.list_search)
        self.list_filter_button=QtWidgets.QPushButton(self._t('Column filters…','列筛选…'));self.list_filter_button.clicked.connect(self._edit_list_filters);row.addWidget(self.list_filter_button)
        reset=QtWidgets.QPushButton(self._t('Clear filters','清除列表筛选'));reset.clicked.connect(self._clear_list_filters);row.addWidget(reset);layout.addLayout(row)
        self.abundance_note=QtWidgets.QLabel();self.abundance_note.setWordWrap(True);layout.addWidget(self.abundance_note)

    @staticmethod
    def _abundance_text(value):
        return f'{value:.6f}' if np.isfinite(value) else '—'

    @staticmethod
    def _metric_values(df, name):
        from glycanextract.core.result_metrics import metric_values
        return metric_values(df,name)

    def _height_filtered_pool(self,pool):
        # Display/export filtering uses original measured heights; never requantify.
        if self.method.get('abs_height_enabled',False):
            valid=self._metric_values(pool,'height')>=float(self.method.get('min_height',0.))
            if 'additional_request' in pool:valid|=pool.additional_request.fillna(False).astype(bool)
            pool=pool.loc[valid].copy()
        return pool

    def _score_pool(self):
        self._apply_unified_display_cutoff();score=pd.to_numeric(self.all_df['score'],errors='coerce')
        from .score_selection import score_mask
        cutoff=self.score_filter.value();op=self.method.get('score_operator','>');mask=score_mask(score,cutoff,op,glycan=self.method.get('extraction_mode_type','Glycan')=='Glycan')
        if 'additional_request' in self.all_df:mask|=self.all_df.additional_request.fillna(False).astype(bool)
        pool=self.all_df[mask].copy()
        if 'instrument_mode' in pool and pool.instrument_mode.eq('RNA').all():
            from glycanextract.core.rna_rules import candidate_rna_mask
            pool=pool.loc[candidate_rna_mask(pool)].copy()
        if 'instrument_mode' in pool:
            glyconuc_mask=pool['instrument_mode'].astype(str).eq('Glyco-nucleoside')
            if glyconuc_mask.any():
                from glycanextract.core.glyconuc_attribution import confirmation_mask
                confirmation=confirmation_mask(pool)
                # Fail closed: missing/unknown confirmation is never a displayable final peak.
                pool=pool.loc[(~glyconuc_mask) | confirmation].copy()
        pool=self._height_filtered_pool(pool)
        for name in ['height','volume','peak_area']:
            values=self._metric_values(pool,name);pool['_display_'+name]=values
            total=float(values.sum());pool[name+'_abundance_pct']=values/total*100. if total>0 else np.nan
        return pool

    def _filter_fields(self):
        pairs=[('code','Glycan','糖型'),('library_name','Composition','糖组成'),('rt','RT','保留时间'),('observed_mz','Observed m/z','实测 m/z'),('theoretical_mz','Theoretical m/z','理论 m/z'),('quant_rt_start','RT start','起始 RT'),('quant_rt_end','RT end','结束 RT'),('feature_id','Feature ID','峰编号'),('_ms2_display','MS2','MS2'),('charge','Charge','电荷态'),('_display_height','Height','峰高'),('height_abundance_pct','Height abundance (%)','峰高丰度 (%)'),('_display_volume','Volume','体积'),('volume_abundance_pct','Volume abundance (%)','体积丰度 (%)'),('_display_peak_area','Peak area','峰面积'),('peak_area_abundance_pct','Peak area abundance (%)','峰面积丰度 (%)'),('ms2_selected_diagnostic_peak_count','Diagnostic ion matched peaks','特征离子匹配谱峰总数'),('score','Score','评分'),('isotope_pattern_score','Isotope Distribution Score','同位素分布评分'),('ppm','Mass error (ppm)','质量误差 (ppm)'),('acceptance_status','Status','状态'),('glycan_diagnostic_ion_types','Diagnostic ion types','诊断离子种类'),('neuac_diagnostic_ions','NeuAc ions','NeuAc 离子'),('neugc_diagnostic_ions','NeuGc ions','NeuGc 离子')]
        return [(key,self._t(en,zh)) for key,en,zh in pairs]

    def _filter_list_rows(self, pool):
        from .score_selection import filter_features
        sub=filter_features(pool,self.result_filter.currentIndex(),self.list_search.text(),self.list_rules,self._ms2_status_for_row,
                            glycan=self.method.get('extraction_mode_type','Glycan')=='Glycan')
        self.abundance_note.setText(self._t('Filtered peaks: ','筛选后峰数：')+f'{len(sub):,}')
        self.abundance_note.setToolTip(self._t('Percentages use the current sample and all active filters.','百分比分母采用当前样品及所有生效筛选条件。'))
        self.list_filter_button.setText(self._t('Filters','列筛选')+f' ({len(self.list_rules)})…')
        return sub.sort_values('rt').reset_index(drop=True)

    def _clear_list_filters(self):
        self.list_rules=[];self.list_search.clear();self.result_filter.setCurrentIndex(3);self._refresh_result_view()

    def _edit_list_filters(self):
        dialog=QtWidgets.QDialog(self);dialog.setWindowTitle(self._t('Column filters (AND)','列筛选（所有条件同时满足）'));dialog.resize(650,400);layout=QtWidgets.QVBoxLayout(dialog);rules=list(self.list_rules)
        row=QtWidgets.QHBoxLayout();field=QtWidgets.QComboBox()
        for key,label in self._filter_fields():field.addItem(label,key)
        op=QtWidgets.QComboBox()
        for label,key in [(self._t('Contains','包含'),'contains'),(self._t('Text equals','文本等于'),'text='),(self._t('Text differs','文本不等于'),'text!='),('>','>'),('>=','>='),('<','<'),('<=','<='),('=','='),('!=','!=')]:op.addItem(label,key)
        value=QtWidgets.QLineEdit();value.setPlaceholderText(self._t('Value','值'));add=QtWidgets.QPushButton(self._t('Add condition','添加条件'))
        for widget in [field,op,value,add]:row.addWidget(widget)
        layout.addLayout(row);items=QtWidgets.QListWidget();layout.addWidget(items)
        labels=dict(self._filter_fields())
        def refresh():
            items.clear()
            for key,operator,v in rules:items.addItem(f'{labels.get(key,key)} {operator} {v}')
        def append():
            v=value.text().strip()
            if not v:return
            if op.currentData() not in ['contains','text=','text!=']:
                try:
                    if not np.isfinite(float(v)):raise ValueError()
                except ValueError:
                    QtWidgets.QMessageBox.warning(dialog,self._t('Filter','筛选'),self._t('Enter a finite number.','请输入有效数值。'));return
            rules.append((field.currentData(),op.currentData(),v));refresh();value.clear()
        add.clicked.connect(append);remove=QtWidgets.QPushButton(self._t('Remove selected','删除选中条件'))
        def delete():
            i=items.currentRow()
            if i>=0:rules.pop(i);refresh()
        remove.clicked.connect(delete);layout.addWidget(remove);refresh()
        buttons=QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.Ok|QtWidgets.QDialogButtonBox.Cancel);buttons.button(QtWidgets.QDialogButtonBox.Ok).setText(self._t('Apply','应用'));buttons.button(QtWidgets.QDialogButtonBox.Cancel).setText(self._t('Cancel','取消'));buttons.accepted.connect(dialog.accept);buttons.rejected.connect(dialog.reject);layout.addWidget(buttons)
        if dialog.exec()==QtWidgets.QDialog.Accepted:self.list_rules=rules;self._refresh_result_view()
