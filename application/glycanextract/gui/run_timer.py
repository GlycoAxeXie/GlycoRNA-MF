"""Nonmodal elapsed-time panel for a complete analysis queue."""
from datetime import datetime
from time import monotonic
from PySide6 import QtCore,QtWidgets

class RunTimerPanel(QtWidgets.QDialog):
    def __init__(self,parent=None):
        super().__init__(parent)
        self.setWindowTitle('Run Time');self.setModal(False);self.resize(350,190)
        layout=QtWidgets.QFormLayout(self)
        self.start_label=QtWidgets.QLabel('—');self.elapsed=QtWidgets.QLabel('00:00:00')
        self.stage=QtWidgets.QLabel('—');self.stage.setWordWrap(True)
        self.end_label=QtWidgets.QLabel('—');self.total=QtWidgets.QLabel('—')
        for name,widget in [('Run Start Time',self.start_label),('Elapsed Time',self.elapsed),
                            ('Current Processing Stage',self.stage),('Run End Time',self.end_label),
                            ('Total Runtime',self.total)]:layout.addRow(name,widget)
        self.timer=QtCore.QTimer(self);self.timer.setInterval(250);self.timer.timeout.connect(self.tick)
        self.started=None

    @staticmethod
    def format_seconds(seconds):
        value=int(max(0,seconds));return f'{value//3600:02d}:{value//60%60:02d}:{value%60:02d}'

    def begin(self):
        self.started=monotonic();self.start_label.setText(datetime.now().strftime('%Y-%m-%d %H:%M:%S'))
        self.elapsed.setText('00:00:00');self.end_label.setText('—');self.total.setText('—')
        self.stage.setText('Starting');self.timer.start();self.show();self.raise_()

    def tick(self):
        if self.started is not None:self.elapsed.setText(self.format_seconds(monotonic()-self.started))

    def finish(self,cancelled=False):
        if self.started is None:return
        self.tick();self.timer.stop();self.end_label.setText(datetime.now().strftime('%Y-%m-%d %H:%M:%S'))
        self.total.setText(self.elapsed.text())
        if cancelled:self.stage.setText('Cancelled')
        self.started=None
