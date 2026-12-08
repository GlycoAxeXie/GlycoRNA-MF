from PySide6 import QtCore
from pathlib import Path
import json,sys,tempfile,copy

class JobController(QtCore.QObject):
 progress=QtCore.Signal(str)
 succeeded=QtCore.Signal(dict)
 failed=QtCore.Signal(str)
 stopped=QtCore.Signal(bool)
 def __init__(self,parent=None):
  super().__init__(parent);self.process=None;self.cancelled=False;self.directories=[]
  self.timer=QtCore.QTimer(self);self.timer.setInterval(250);self.timer.timeout.connect(self._poll)
 @property
 def running(self):return self.process is not None and self.process.state()!=QtCore.QProcess.NotRunning
 def start(self,config):
  if self.running:raise RuntimeError('A job is already running')
  self.cancelled=False;self.directory=Path(tempfile.mkdtemp(prefix='GlycanExtract_'));self.directories.append(self.directory)
  self.config=dict(copy.deepcopy(config),output_dir=str(self.directory));path=self.directory/'job.json';path.write_text(json.dumps(self.config),encoding='utf8')
  self.process=QtCore.QProcess(self)
  env=QtCore.QProcessEnvironment.systemEnvironment();env.insert('OPENBLAS_NUM_THREADS','1');env.insert('OMP_NUM_THREADS','1');self.process.setProcessEnvironment(env)
  self.process.finished.connect(self._finish);self.process.errorOccurred.connect(self._error)
  args=['--worker',str(path)]
  if not getattr(sys,'frozen',False):args.insert(0,str(Path(__file__).resolve().parents[2]/'app.py'))
  self.process.start(sys.executable,args);self.timer.start()
 def cancel(self):
  if self.running:
   self.cancelled=True
   if self.config.get('operation')=='batch':
    (self.directory/'cancel.request').write_text('cancel')
    process=self.process
    QtCore.QTimer.singleShot(4000,lambda:self._kill_tree(process) if process.state()!=QtCore.QProcess.NotRunning else None)
   else:self._kill_tree(self.process)
 def _kill_tree(self,process):
  try:
   import psutil
   parent=psutil.Process(int(process.processId()))
   for child in reversed(parent.children(recursive=True)):
    try:child.kill()
    except psutil.NoSuchProcess:pass
  except (ImportError,ValueError,psutil.NoSuchProcess):pass
  process.kill()
 def _poll(self):
  try:self.progress.emit(json.loads((self.directory/'progress.json').read_text(encoding='utf8'))['message'])
  except (OSError,ValueError):pass
 def _error(self,error):
  if error==QtCore.QProcess.FailedToStart:
   self.timer.stop();self.failed.emit('无法启动检测进程：'+self.process.errorString());self.stopped.emit(False)
 def _finish(self,code,status):
  self.timer.stop();self._poll()
  if self.cancelled:self.stopped.emit(True);return
  try:
   result=json.loads((self.directory/'result.json').read_text(encoding='utf8'))
   if code or not result.get('ok'):raise RuntimeError(result.get('error','检测进程异常结束'))
   self.succeeded.emit(result)
  except Exception as exc:self.failed.emit(str(exc))
  finally:self.stopped.emit(False)
