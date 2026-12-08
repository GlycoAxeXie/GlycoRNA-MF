"""Full Input library editor for Glycan and RNA, with protected built-ins."""
from pathlib import Path
from PySide6 import QtCore, QtWidgets
from glycanextract.core.library_editor import columns,read_editable,validate_entries,write_editable

class LibraryEditorDialog(QtWidgets.QDialog):
    def __init__(self,library_path=None,builtins=(),parent=None,mode='Glycan'):
        super().__init__(parent)
        self.mode=mode;self.cols=columns(mode)
        self._t=parent._t if parent is not None and hasattr(parent,'_t') else lambda en,zh:en
        self.setWindowTitle(self._t(f'{mode} Library Editor',f'{mode} 数据库编辑器'));self.resize(1240,740)
        self.saved_path=None;self.builtin_paths={Path(p).resolve() for p in builtins}
        self.source=Path(library_path).resolve() if library_path else None
        layout=QtWidgets.QVBoxLayout(self)
        layout.addWidget(QtWidgets.QLabel(self._t('Input fields are preserved. Built-in libraries must be saved as custom copies.','保留 Input 原始字段；内置库必须另存为自定义副本。')))
        bar=QtWidgets.QHBoxLayout()
        for title,callback in [(self._t('Add Compound','新增'),self.add_row),(self._t('Delete Compound','删除'),self.remove_rows),
                               (self._t('Edit Additional','编辑 Additional'),self.edit_additional),(self._t('Load CSV','打开数据库'),self.load_csv),
                               (self._t('Save Library','保存数据库'),self.save_as)]:
            button=QtWidgets.QPushButton(title);button.clicked.connect(callback);bar.addWidget(button)
        bar.addStretch();layout.addLayout(bar)
        self.table=QtWidgets.QTableWidget(0,len(self.cols),self);self.table.setHorizontalHeaderLabels(self.cols)
        self.table.setAlternatingRowColors(True);self.table.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectRows)
        self.table.horizontalHeader().setStretchLastSection(True);layout.addWidget(self.table)
        self.counter=QtWidgets.QLabel();layout.addWidget(self.counter)
        close=QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.Close);close.rejected.connect(self.reject);layout.addWidget(close)
        if self.source:self._load(self.source)
        else:self.add_row()

    def _load(self,path):
        rows=read_editable(path,self.mode);self.table.setRowCount(0)
        for row in rows:self.add_row(row)
        self.source=Path(path).resolve()

    def add_row(self,record=None):
        i=self.table.rowCount();self.table.insertRow(i)
        for j,key in enumerate(self.cols):self.table.setItem(i,j,QtWidgets.QTableWidgetItem(str((record or {}).get(key,'') or '')))
        self.counter.setText(f'{self.table.rowCount()} entries')

    def remove_rows(self):
        for i in sorted({x.row() for x in self.table.selectedIndexes()},reverse=True):self.table.removeRow(i)
        self.counter.setText(f'{self.table.rowCount()} entries')

    def edit_additional(self):
        row=self.table.currentRow()
        if row<0:return
        item=self.table.item(row,len(self.cols)-1)
        from .additional_dialog import AdditionalDialog
        dialog=AdditionalDialog(item.text(),self.mode,self)
        if dialog.exec()==QtWidgets.QDialog.Accepted:item.setText(dialog.value())

    def load_csv(self):
        p,_=QtWidgets.QFileDialog.getOpenFileName(self,'Load Input library','','CSV (*.csv)')
        if p:
            try:self._load(p)
            except Exception as exc:QtWidgets.QMessageBox.warning(self,'Invalid library',str(exc))

    def _entries(self):
        return validate_entries([{key:(self.table.item(i,j).text() if self.table.item(i,j) else '')
                                  for j,key in enumerate(self.cols)} for i in range(self.table.rowCount())],self.mode)

    def save_as(self):
        try:rows=self._entries()
        except Exception as exc:QtWidgets.QMessageBox.warning(self,'Invalid library',str(exc));return
        directory=QtCore.QStandardPaths.writableLocation(QtCore.QStandardPaths.AppDataLocation)
        p,_=QtWidgets.QFileDialog.getSaveFileName(self,'Save custom library',str(Path(directory)/f'{self.mode}_Custom_Library.csv'),'CSV (*.csv)')
        if not p:return
        path=Path(p).with_suffix('.csv')
        if path.resolve() in self.builtin_paths:
            QtWidgets.QMessageBox.warning(self,'Protected library','Save a custom copy; the original library is read-only.');return
        try:write_editable(path,rows,self.mode)
        except Exception as exc:QtWidgets.QMessageBox.warning(self,'Save failed',str(exc));return
        self.saved_path=path.resolve();self.accept()
