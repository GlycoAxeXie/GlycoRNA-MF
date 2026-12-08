"""Draw every native peak path once; viewport transforms reuse the picture."""
import numpy as np
import pyqtgraph as pg
from PySide6 import QtCore,QtGui
from collections import OrderedDict

class PeakPathCache:
 def __init__(self,max_points=400000):
  self.entries=OrderedDict();self.points=0;self.max_points=max_points
 def get(self,key):
  value=self.entries.get(key)
  if value is not None:self.entries.move_to_end(key)
  return value[0] if value is not None else None
 def put(self,key,value,count):
  if key is None or count>self.max_points:return
  if key in self.entries:
   _,old=self.entries.pop(key);self.points-=old
  while self.entries and self.points+count>self.max_points:
   _,(_,old)=self.entries.popitem(last=False);self.points-=old
  self.entries[key]=(value,count);self.points+=count

class PeakOverviewItem(pg.GraphicsObject):
 def __init__(self,segments,width=1.6,fill_alpha=175,path_cache=None):
  super().__init__();self.setCacheMode(self.CacheMode.DeviceCoordinateCache);self.paths=[];self.bounds=QtCore.QRectF();self.all_picture=QtGui.QPicture()
  ordered=sorted(segments,key=lambda item:float(np.max(item[1])));self.heights=[float(np.max(item[1])) for item in ordered]
  if not ordered:return
  left=min(float(np.min(item[0])) for item in ordered);right=max(float(np.max(item[0])) for item in ordered)
  self.bounds=QtCore.QRectF(left,0.,max(right-left,1e-12),max(self.heights[-1],1e-12));starts=[];ends=[];styles={}
  for item in ordered:
   x,y,color=item[:3];key=item[3] if len(item)>3 else None
   if color not in styles:
    q=QtGui.QColor(color);fill=QtGui.QColor(round(q.red()*.4+255*.6),round(q.green()*.4+255*.6),round(q.blue()*.4+255*.6),int(fill_alpha));styles[color]=(pg.mkPen(q,width=width,cosmetic=True),QtGui.QBrush(fill))
   cached=path_cache.get(key) if path_cache is not None and key is not None else None
   if cached is None:
    line=pg.arrayToQPath(x,y,connect='all',finiteCheck=False);path=QtGui.QPainterPath(line);path.lineTo(float(x[-1]),0.);path.lineTo(float(x[0]),0.);path.closeSubpath();path.setFillRule(QtCore.Qt.WindingFill)
    if path_cache is not None and key is not None:path_cache.put(key,(line,path),len(x))
   else:line,path=cached
   self.paths.append((line,path,*styles[color]));starts.append(float(x[0]));ends.append(float(x[-1]))
  self.starts=np.asarray(starts);self.ends=np.asarray(ends);self.maxima=np.asarray(self.heights)
  p=QtGui.QPainter(self.all_picture)
  try:
   p.setRenderHint(QtGui.QPainter.Antialiasing,True)
   for line,path,pen,brush in self.paths:
    p.setPen(QtCore.Qt.NoPen);p.setBrush(brush);p.drawPath(path);p.setBrush(QtCore.Qt.NoBrush);p.setPen(pen);p.drawPath(line)
  finally:p.end()
 def paint(self,painter,*args):
  if not self.paths:return
  painter.drawPicture(QtCore.QPointF(0.,0.),self.all_picture)
 def boundingRect(self):return self.bounds
 def dataBounds(self,axis,frac=1.,orthoRange=None):return (self.bounds.left(),self.bounds.right()) if axis==0 else (self.bounds.top(),self.bounds.bottom())
