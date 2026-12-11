"""GlycoRNA-EX presentation assets; no analysis or method-setting changes."""
from pathlib import Path
from PySide6 import QtCore, QtGui, QtWidgets

APP_NAME='GlycoRNA-MF'
ASSETS=Path(__file__).resolve().parents[1]/'assets'


def _brand_pixmap():
    pixmap = QtGui.QPixmap(str(ASSETS / 'GlycoRNA-MF_icon_lavender.png'))
    if pixmap.isNull():
        raise RuntimeError('GlycoRNA-MF startup icon is missing.')
    return pixmap


def application_icon():
    return QtGui.QIcon(_brand_pixmap())


def startup_splash(app):
    source=_brand_pixmap()
    screen=app.primaryScreen()
    ratio=float(screen.devicePixelRatio()) if screen is not None else 1.
    side=min(420,max(240,int(screen.availableGeometry().height()*.45))) if screen is not None else 420
    pixels=source.scaled(round(side*ratio),round(side*ratio),
                         QtCore.Qt.KeepAspectRatio,QtCore.Qt.SmoothTransformation)
    pixels.setDevicePixelRatio(ratio)
    splash=QtWidgets.QSplashScreen(pixels,QtCore.Qt.WindowStaysOnTopHint)
    splash.setAttribute(QtCore.Qt.WA_TranslucentBackground,True)
    splash.setWindowIcon(application_icon())
    splash.show()
    # Paint before importing the scientific GUI and constructing its widgets.
    app.processEvents()
    return splash


class BrandLogo(QtWidgets.QWidget):
    def __init__(self,parent=None):
        super().__init__(parent)
        self._source=QtGui.QPixmap(str(ASSETS/'glycorna_ex_logo.png'))
        self.setFixedSize(90,64)
        self.setToolTip(APP_NAME)
        self.setAccessibleName(APP_NAME+' logo')

    def paintEvent(self,event):
        painter=QtGui.QPainter(self)
        painter.setRenderHint(QtGui.QPainter.SmoothPixmapTransform,True)
        # Show the original molecular motif above a native, editable app name.
        # The source's embedded EX wordmark is outside the sampled top region.
        painter.drawPixmap(QtCore.QRect(15,0,60,45),self._source,
                           QtCore.QRect(0,0,self._source.width(),round(self._source.height()*.76)))
        font=painter.font();font.setBold(True);font.setPixelSize(10);painter.setFont(font)
        painter.setPen(QtGui.QColor('#4b388b'))
        painter.drawText(QtCore.QRect(0,45,90,17),QtCore.Qt.AlignCenter,APP_NAME)


def add_toolbar_brand(toolbar):
    header=QtWidgets.QWidget(toolbar)
    layout=QtWidgets.QHBoxLayout(header)
    layout.setContentsMargins(4,2,14,2);layout.setSpacing(8)
    logo=BrandLogo(header);layout.addWidget(logo)
    toolbar.addWidget(header)
    return header
