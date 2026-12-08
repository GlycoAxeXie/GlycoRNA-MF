"""Live Chinese/English UI text translation. This module never edits assay data."""
import re
from PySide6 import QtWidgets, QtGui

# Labels inherited from early GUI revisions which did not use MainWindow._t.
STATIC={
    'MS1 Tolerance (ppm)':'MS1 容差 (ppm)','MS2 Tolerance (ppm)':'MS2 容差 (ppm)','Molecular':'分子模式','Library':'糖库','Export':'导出',
    'Results CSV':'结果 CSV','Results Excel':'结果 Excel',
    'Abundance CSV':'丰度 CSV','Combined abundance':'合并丰度',
    'Advanced CSV':'高级 CSV','Chromatogram SVG':'色谱图 SVG',
    'Combined results CSV':'合并结果 CSV',
    'Review':'待复核','Ambiguous':'归属不明确','Accepted':'已通过',
    'Retention Time':'保留时间','Intensity':'强度',
    'm/z start':'m/z 起点','m/z end':'m/z 终点',
    'Source':'来源','Compounds':'化合物列表',
}

_PROGRESS=(
    (r'正在提取当前页色谱和 MS1 谱图…','Extracting chromatograms and MS1 spectra for the current page…'),
    (r'正在读取质谱数据…','Reading mass spectrometry data…'),
    (r'正在检测糖库：','Searching glycan library: '),
    (r'检测完成：','Detection complete: '),
    (r' 个候选；正在计算 Volume…',' candidates; calculating Volume…'),
    (r'正在读取全部 MS2 并匹配糖诊断离子…','Reading MS2 scans and matching glycan diagnostic ions…'),
    (r'MS2 完成：','MS2 complete: '),
    (r' 个扫描',' scans'),
    (r'完成：','Complete: '),
    (r' 个候选',' candidates'),
    (r'队列 ','Queue '),
    (r'正在写入合并 Excel…','Writing merged Excel…'),
    (r'合并结果 ','Combining results '),
    (r'RNA：MS1检测 → MS2归属 → Volume/Peak Area定量…','RNA: MS1 detection → MS2 assignment → Volume/Peak Area quantitation…'),
    (r'RNA：正在匹配 RNA Product m/z…','RNA: matching RNA Product m/z…'),
    (r'无法启动检测进程：','Could not start the detection process: '),
    (r'检测进程异常结束','Detection process exited unexpectedly'),
    (r'：',': '),
)

def translate_progress(message,language):
    if language!='en':return message
    value=str(message)
    for chinese,english in _PROGRESS:value=re.sub(chinese,english,value)
    return value

def translate_window(window,previous,language):
    reverse={value:key for key,value in STATIC.items()}
    pairs=window._language_pairs
    def convert(value):
        # Initialization may contain legacy English labels mixed with _t labels.
        # Never translate a label that is already in the requested language.
        chinese=any('\u4e00'<=c<='\u9fff' for c in value)
        if language=='zh':return value if chinese else pairs.get(value,STATIC.get(value,value))
        return pairs.get(value,reverse.get(value,value)) if chinese else value
    def convert_plot_title(value):
        translated=convert(value)
        if language=='en' and translated==value:
            for chinese,english in sorted(((k,v) for k,v in {**reverse,**pairs}.items()
                                           if any('\u4e00'<=c<='\u9fff' for c in k)),
                                          key=lambda item:len(item[0]),reverse=True):
                translated=translated.replace(chinese,english)
        return translated
    # Convert an existing widget in-place instead of rebuilding/rebinding
    # GUI elements while potentially expensive LC-MS jobs are running.
    for action in window.findChildren(QtGui.QAction):
        action.setText(convert(action.text()))
        if action.toolTip():action.setToolTip(convert(action.toolTip()))
    for widget in window.findChildren(QtWidgets.QWidget):
        if widget.toolTip():widget.setToolTip(convert(widget.toolTip()))
        if isinstance(widget,QtWidgets.QLineEdit) and widget.placeholderText():
            widget.setPlaceholderText(convert(widget.placeholderText()))
        if isinstance(widget,QtWidgets.QDialog) and widget.windowTitle():
            widget.setWindowTitle(convert(widget.windowTitle()))
        if isinstance(widget,(QtWidgets.QLabel,QtWidgets.QAbstractButton,QtWidgets.QGroupBox,QtWidgets.QDockWidget)):
            if isinstance(widget,QtWidgets.QLabel):widget.setText(convert(widget.text()))
            elif isinstance(widget,QtWidgets.QAbstractButton):widget.setText(convert(widget.text()))
            elif isinstance(widget,QtWidgets.QDockWidget):widget.setWindowTitle(convert(widget.windowTitle()))
            else:widget.setTitle(convert(widget.title()))
        if isinstance(widget,QtWidgets.QComboBox) and widget is not getattr(window,'_inline_controls',{}).get('extraction_mode_type'):
            current=widget.currentIndex()
            blocker=QtWidgets.QApplication.instance()
            widget.blockSignals(True)
            for i in range(widget.count()):widget.setItemText(i,convert(widget.itemText(i)))
            widget.setCurrentIndex(current)
            widget.blockSignals(False)
        if isinstance(widget,QtWidgets.QTabWidget):
            for i in range(widget.count()):widget.setTabText(i,convert(widget.tabText(i)))
        if isinstance(widget,(QtWidgets.QTableWidget,QtWidgets.QTableView)) and hasattr(widget,'horizontalHeaderItem'):
            for i in range(widget.columnCount()):
                item=widget.horizontalHeaderItem(i)
                if item:item.setText(convert(item.text()))
        if isinstance(widget,QtWidgets.QTreeWidget):
            def visit(item):
                for j in range(item.columnCount()):item.setText(j,convert(item.text(j)))
                for n in range(item.childCount()):visit(item.child(n))
            for i in range(widget.topLevelItemCount()):visit(widget.topLevelItem(i))
    if hasattr(window,'_ui_language_selector'):
        selector=window._ui_language_selector
        selector.blockSignals(True);selector.setCurrentIndex(1 if language=='zh' else 0);selector.blockSignals(False)
    for plot in ('chrom','xic','spec','ms2_plot'):
        target=getattr(window,plot,None)
        if target is None:continue
        try:
            title=target.getPlotItem().titleLabel.text
            if title:target.setTitle(convert_plot_title(title))
            if plot in ('chrom','xic'):target.getAxis('bottom').enableAutoSIPrefix(False)
            target.setLabel('bottom', '保留时间' if language=='zh' else 'Retention Time', units='min') if plot in ('chrom','xic') else None
            target.setLabel('left', '强度' if language=='zh' else 'Intensity') if plot in ('chrom','xic') else None
        except (AttributeError,TypeError):pass
