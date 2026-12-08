"""Independent five-column editor for the glyco-nucleoside compound library."""
import csv
import os
from pathlib import Path

from PySide6 import QtCore, QtWidgets
from glycanextract.core.glyco_nucleoside import HEADERS, load_library


def managed_library_path():
    return Path(QtCore.QStandardPaths.writableLocation(QtCore.QStandardPaths.AppDataLocation))/'Glyco-nucleoside_Library.csv'


def active_library_path():
    stored=QtCore.QSettings('GlycanExtract','GlycanExtract').value('glyconuc_library_path','')
    path=Path(stored) if stored else managed_library_path()
    return str(path) if path.is_file() else None


class GlyconucLibraryEditor(QtWidgets.QDialog):
    def __init__(self,source=None,parent=None):
        super().__init__(parent)
        self._t=parent._t if parent is not None and hasattr(parent,'_t') else lambda en,zh:en
        self.setWindowTitle('Glyco-nucleoside Library Editor');self.resize(1160,650);self.saved_path=None
        layout=QtWidgets.QVBoxLayout(self)
        title=QtWidgets.QLabel('Glyco-nucleoside Library Editor');title.setStyleSheet('font-size:16px;font-weight:600;color:#174b78');layout.addWidget(title)
        layout.addWidget(QtWidgets.QLabel(self._t(
            'Blank RNA Signature uses the built-in RNA library; blank Glycan Signature uses the built-in nine-ion signatures. Separate m/z values with semicolons.',
            'RNA Signature 留空使用内置 RNA 库；Glycan Signature 留空使用内置九种诊断离子。多个 m/z 用英文分号分隔。')))
        bar=QtWidgets.QHBoxLayout()
        for label,action in [(self._t('Add Compound','新增化合物'),self.add_compound),
                             (self._t('Delete Compound','删除化合物'),self.delete_compounds),
                             (self._t('Edit Compound','编辑化合物'),self.edit_compound),
                             (self._t('Save Library','保存数据库'),self.save_library)]:
            button=QtWidgets.QPushButton(label);button.clicked.connect(action);bar.addWidget(button)
        bar.addStretch();layout.addLayout(bar)
        self.table=QtWidgets.QTableWidget(0,len(HEADERS),self);self.table.setHorizontalHeaderLabels(HEADERS)
        self.table.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectRows)
        self.table.setSelectionMode(QtWidgets.QAbstractItemView.ExtendedSelection)
        self.table.setAlternatingRowColors(True)
        self.table.horizontalHeader().setSectionResizeMode(QtWidgets.QHeaderView.Stretch)
        layout.addWidget(self.table)
        self.status=QtWidgets.QLabel();layout.addWidget(self.status)
        close=QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.Close);close.rejected.connect(self.reject);layout.addWidget(close)
        source=source or active_library_path()
        if source:
            with Path(source).open(encoding='utf-8-sig',newline='') as handle:
                reader=csv.DictReader(handle)
                if tuple(reader.fieldnames or ())!=HEADERS:raise ValueError('The selected library must have the five glyco-nucleoside columns.')
                for record in reader:self.add_compound(record)
        self._status()

    def _status(self):
        self.status.setText(self._t(f'{self.table.rowCount()} compounds. Empty signatures use the original built-in resources.',
                                     f'{self.table.rowCount()} 条记录。留空的 Signature 调用原有内置资源。'))

    def add_compound(self,record=None):
        row=self.table.rowCount();self.table.insertRow(row)
        for col,key in enumerate(HEADERS):
            item=QtWidgets.QTableWidgetItem(str((record or {}).get(key,'') or ''))
            if col>=3:item.setToolTip('Blank: built-in RNA library' if col==3 else 'Blank: built-in nine Glycan diagnostic ions')
            self.table.setItem(row,col,item)
        self.table.setCurrentCell(row,0);self._status()

    def delete_compounds(self):
        for row in sorted({item.row() for item in self.table.selectedIndexes()},reverse=True):self.table.removeRow(row)
        self._status()

    def edit_compound(self):
        row=self.table.currentRow()
        if row<0:self.add_compound();return
        self.table.editItem(self.table.item(row,max(0,self.table.currentColumn())))

    def save_library(self):
        target=managed_library_path();target.parent.mkdir(parents=True,exist_ok=True)
        temporary=target.with_suffix('.csv.partial')
        try:
            with temporary.open('w',encoding='utf-8-sig',newline='') as handle:
                writer=csv.DictWriter(handle,fieldnames=HEADERS);writer.writeheader()
                for row in range(self.table.rowCount()):
                    writer.writerow({key:(self.table.item(row,col).text().strip() if self.table.item(row,col) else '')
                                     for col,key in enumerate(HEADERS)})
            load_library(temporary)
            os.replace(temporary,target)
        except (OSError,ValueError) as exc:
            temporary.unlink(missing_ok=True)
            QtWidgets.QMessageBox.warning(self,self._t('Invalid library','数据库无效'),str(exc));return
        QtCore.QSettings('GlycanExtract','GlycanExtract').setValue('glyconuc_library_path',str(target))
        self.saved_path=str(target);self._status()
        QtWidgets.QMessageBox.information(self,self._t('Library saved','数据库已保存'),str(target))
