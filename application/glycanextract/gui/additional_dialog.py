"""Structured Additional editor, serialized into the single Additional CSV cell."""
import json
from PySide6 import QtWidgets
from glycanextract.core.additional_search import parse_additional

class AdditionalDialog(QtWidgets.QDialog):
    def __init__(self,text='',mode='Glycan',parent=None):
        super().__init__(parent);self.mode=mode;self.setWindowTitle('Additional MS1 + MS2 search')
        try:data=json.loads(text) if text else {}
        except ValueError:data={}
        layout=QtWidgets.QFormLayout(self);self.inputs={}
        for key in ('Composition','Signature','Formula','Neutral Mass'):
            editor=QtWidgets.QLineEdit(str(data.get(key,'') or ''));self.inputs[key]=editor;layout.addRow(key,editor)
        layout.addRow(QtWidgets.QLabel('Signature: m/z values separated by semicolons. RNA novel compounds require Formula or Neutral Mass and Formula.'))
        controls=QtWidgets.QDialogButtonBox(QtWidgets.QDialogButtonBox.Ok|QtWidgets.QDialogButtonBox.Cancel)
        controls.accepted.connect(self._accept);controls.rejected.connect(self.reject);layout.addRow(controls)

    def value(self):
        record={key:editor.text().strip() for key,editor in self.inputs.items() if editor.text().strip()}
        return json.dumps(record,ensure_ascii=False,separators=(',',':')) if record else ''

    def _accept(self):
        try:parse_additional(self.value(),self.mode)
        except ValueError as exc:QtWidgets.QMessageBox.warning(self,'Additional',str(exc));return
        self.accept()
