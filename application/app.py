import sys

def main():
    if len(sys.argv)>3 and sys.argv[1]=='--rna-stage':
        from glycanextract.gui.desktop_jobs import main as staged
        return staged(sys.argv[2],sys.argv[3])
    if len(sys.argv)>2 and sys.argv[1]=='--worker':
        import json
        from pathlib import Path
        cfg=json.loads(Path(sys.argv[2]).read_text(encoding='utf8'))
        if cfg.get('operation') in ('detect','rna_detect') and cfg.get('method',{}).get('extraction_mode_type')=='RNA':
            from glycanextract.gui.desktop_jobs import main as staged
            return staged(sys.argv[2])
        from glycanextract.core.gui_worker import run_job
        return run_job(sys.argv[2])
    from PySide6 import QtCore, QtGui, QtWidgets
    from glycanextract.gui.branding import APP_NAME,application_icon,startup_splash
    QtGui.QGuiApplication.setHighDpiScaleFactorRoundingPolicy(QtCore.Qt.HighDpiScaleFactorRoundingPolicy.PassThrough)
    if sys.platform=='win32':
        import ctypes
        try:ctypes.windll.shell32.SetCurrentProcessExplicitAppUserModelID('GlycoRNA.EX.TEST2')
        except (AttributeError,OSError):pass
    app=QtWidgets.QApplication(sys.argv);app.setApplicationName(APP_NAME);app.setApplicationDisplayName(APP_NAME)
    # Keep the existing preference namespace compatible with saved methods.
    app.setOrganizationName('GlycanExtract');app.setWindowIcon(application_icon())
    splash=startup_splash(app)
    from glycanextract.gui.main_window import MainWindow
    w=MainWindow();w.setWindowIcon(application_icon());w.showMaximized()
    QtCore.QTimer.singleShot(0,lambda:splash.finish(w))
    return app.exec()
if __name__=='__main__':raise SystemExit(main())
