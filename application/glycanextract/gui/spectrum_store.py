"""Disk-backed source MS2 display cache; no analysis or quantitation mutations."""
from pathlib import Path
import sqlite3,pickle,tempfile,zlib,shutil
from PySide6 import QtCore
from glycanextract.core.ms2 import MS2Scan,_value
from glycanextract.core.mzml import _cv,_decode_array
import xml.etree.ElementTree as ET

class SpectrumStore:
    def __init__(self,path,owned=False):self.path=path;self.owned=owned
    def close(self):
        if self.owned:
            shutil.rmtree(Path(self.path).parent,ignore_errors=True);self.owned=False
    def __del__(self):
        try:self.close()
        except Exception:pass
    def by_id(self,native_id):
        with sqlite3.connect(self.path) as db:rows=db.execute('SELECT data FROM spectra WHERE id=?',(native_id,)).fetchall()
        return [pickle.loads(zlib.decompress(r[0])) for r in rows]
    def for_feature(self,rt,mz,mode,window,ppm):
        with sqlite3.connect(self.path) as db:
            if mode=='DIA':rows=db.execute('SELECT data FROM spectra WHERE rt BETWEEN ? AND ? AND lo<=? AND hi>=? ORDER BY abs(rt-?), id',(rt-window,rt+window,mz,mz,rt)).fetchall()
            else:rows=db.execute('SELECT data FROM spectra WHERE rt BETWEEN ? AND ? AND pre BETWEEN ? AND ? ORDER BY abs(rt-?), id',(rt-window,rt+window,mz*(1-ppm*1e-6),mz*(1+ppm*1e-6),rt)).fetchall()
        return [pickle.loads(zlib.decompress(r[0])) for r in rows]

class SpectrumLoader(QtCore.QThread):
    ready=QtCore.Signal(object);failed=QtCore.Signal(str);progress=QtCore.Signal(int)
    def __init__(self,source,parent=None):super().__init__(parent);self.source=source
    def run(self):
        target=None;published=False
        try:
            from glycanextract.core.input_formats import prepared_ms1_input
            target=str(Path(tempfile.mkdtemp(prefix='ge_ms2_display_'))/'spectra.sqlite')
            with prepared_ms1_input(self.source,include_ms2=True) as source,sqlite3.connect(target) as db:
                db.execute('CREATE TABLE spectra (rt REAL,pre REAL,lo REAL,hi REAL,id TEXT,data BLOB)');count=0
                from glycanextract.core.scan_store import prime
                scans=prime(source,getattr(self.parent(),'_scan_cache_dir',None))['ms2']
                for item in scans:
                    if self.isInterruptionRequested():return
                    db.execute('INSERT INTO spectra VALUES(?,?,?,?,?,?)',(item.rt,item.precursor_mz,item.isolation_lower,item.isolation_upper,item.native_id,zlib.compress(pickle.dumps(item,protocol=5),1)));count+=1
                    if count%1000==0:self.progress.emit(count)
                db.execute('CREATE INDEX rt_index ON spectra(rt)');db.execute('CREATE INDEX id_index ON spectra(id)')
            self.ready.emit(SpectrumStore(target,owned=True));published=True
        except Exception as exc:self.failed.emit(str(exc))
        finally:
            if target is not None and not published:shutil.rmtree(Path(target).parent,ignore_errors=True)
