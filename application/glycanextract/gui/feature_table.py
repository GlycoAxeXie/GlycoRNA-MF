"""Complete native Qt table populated once per result set."""
import math
from PySide6 import QtCore,QtGui,QtWidgets
R=QtCore.Qt
D=int(R.DisplayRole);C=int(R.CheckStateRole);U=int(R.UserRole);F=int(R.ForegroundRole)
def text(v):
 if v is None:return ''
 try:
  if math.isnan(v):return ''
 except (TypeError,ValueError):pass
 return str(v)
def sortkey(v):
 try:
  n=float(v);return (0,n) if math.isfinite(n) else (2,'')
 except (ValueError,TypeError):return (1,text(v).casefold())
class Cell:
 def __init__(self,t,i,j):self.t=t;self.i=i;self.j=j
 def row(self):return self.i
 def column(self):return self.j
 def data(self,r):return self.t.value(self.i,self.j,int(r))
 def setData(self,r,v):self.t.put(self.i,self.j,int(r),v)
 def text(self):return self.data(D) or ''
 def checkState(self):return self.data(C)
 def setCheckState(self,v):self.setData(C,v)
 def setForeground(self,v):self.setData(F,QtGui.QBrush(v))

class DisplayModel(QtGui.QStandardItemModel):
 """Expose result values without allocating a QStandardItem for every cell."""
 def __init__(self,table):
  super().__init__(table);self.table=table
 def data(self,index,role=R.DisplayRole):
  if index.isValid() and 0<=index.row()<len(self.table.rows):
   return self.table.value(index.row(),index.column(),int(role))
  return None
 def flags(self,index):
  flags=super().flags(index)
  return flags|R.ItemIsUserCheckable if index.isValid() and index.column()==0 else flags

class FeatureTableWidget(QtWidgets.QTableView):
 itemSelectionChanged=QtCore.Signal();cellClicked=QtCore.Signal(int,int);cellDoubleClicked=QtCore.Signal(int,int);itemChanged=QtCore.Signal(object)
 def __init__(self,rows=0,columns=0,parent=None):
  super().__init__(parent);self.rows=[];self.values=[];self.colors=[];self.checked=[];self.extra={};self.loading=False;self.setModel(DisplayModel(self))
  self.setColumnCount(columns);self.setWordWrap(False);self.setEditTriggers(self.EditTrigger.NoEditTriggers)
  self.selectionModel().selectionChanged.connect(lambda *a:self.itemSelectionChanged.emit());self.clicked.connect(lambda i:self.cellClicked.emit(i.row(),i.column()));self.doubleClicked.connect(lambda i:self.cellDoubleClicked.emit(i.row(),i.column()))
  self.model().itemChanged.connect(self.native_changed);self.verticalHeader().setDefaultSectionSize(24);self.verticalHeader().setSectionResizeMode(QtWidgets.QHeaderView.Fixed)
 def value(self,i,j,r):
  if (i,j,r) in self.extra:return self.extra[i,j,r]
  if r==D:return self.values[i][j-2] if j>=2 else ('■' if j==1 else '')
  if j==0:
   if r==C:return R.Checked if self.checked[i] else R.Unchecked
   if r==U+1:return (0,int(self.checked[i]))
  if j==1:
   if r==U:return self.colors[i]
   if r==U+1:return (1,self.colors[i])
   if r==F:return QtGui.QBrush(QtGui.QColor(self.colors[i]))
  if j>=2:
   if r==U+1:return sortkey(self.rows[i][j-2])
   if r==int(R.ToolTipRole):return self.values[i][j-2]
 def put(self,i,j,r,v):
  if j==0 and r==C:self.checked[i]=v==R.Checked
  elif j==1 and r==U:self.colors[i]=v
  else:self.extra[i,j,r]=v
  item=self.model().item(i,j)
  if item is not None:
   m=self.model();old=m.blockSignals(True);item.setData(v,r)
   if j==1 and r==U:item.setForeground(self.value(i,j,F))
   m.blockSignals(old)
  m=self.model();m.dataChanged.emit(m.index(i,j),m.index(i,j),[r])
  self.itemChanged.emit(Cell(self,i,j))
 def native_changed(self,item):
  i,j=item.row(),item.column()
  if j==0 and i<len(self.checked):self.checked[i]=item.checkState()==R.Checked
  self.itemChanged.emit(Cell(self,i,j))
 def fill(self,i,j):
  item=QtGui.QStandardItem(self.value(i,j,D));self.model().setItem(i,j,item)
  if j==0:item.setCheckable(True);item.setCheckState(R.Checked if self.checked[i] else R.Unchecked)
  if j==1:item.setForeground(self.value(i,j,F))
  for role in (F,int(R.BackgroundRole),int(R.TextAlignmentRole),int(R.FontRole)):
   if (i,j,role) in self.extra:item.setData(self.extra[i,j,role],role)
  if j>=2:item.setToolTip(self.value(i,j,int(R.ToolTipRole)))
 def warm(self):
  m=self.model();old=m.blockSignals(True)
  for i in range(len(self.rows)):
   for j in range(self.columnCount()):self.fill(i,j)
  m.blockSignals(old)
 def load_frame(self,frame,colors,checked,prefix):
  self.loading=True;m=self.model();m.clear();self.rows=list(frame.itertuples(index=False,name=None))
  if 'Glycan Score' in frame:
   frame=frame.copy(deep=False)
   frame['Glycan Score']=frame['Glycan Score'].map(lambda v:f'{v:.2f}' if text(v) else '')
  self.values=[tuple(map(text,row)) for row in frame.itertuples(index=False,name=None)]
  self.colors=list(colors);self.checked=list(checked);self.extra={}
  self._headers=list(prefix)+list(frame.columns);m.setColumnCount(len(self._headers));m.setRowCount(len(self.rows));m.setHorizontalHeaderLabels(self._headers);self.loading=False
 def reorder(self,order):
  current=self.currentIndex()
  m=self.model();selected=[i.row() for i in self.selectionModel().selectedRows()];inv={old:new for new,old in enumerate(order)}
  headers=[m.headerData(j,R.Horizontal,R.DisplayRole) for j in range(m.columnCount())]
  self.rows=[self.rows[i] for i in order];self.values=[self.values[i] for i in order];self.colors=[self.colors[i] for i in order];self.checked=[self.checked[i] for i in order];self.extra={(inv[i],j,r):v for (i,j,r),v in self.extra.items()}
  m.clear();m.setColumnCount(len(headers));m.setRowCount(len(self.rows));m.setHorizontalHeaderLabels(headers);self._headers=headers;self.clearSelection()
  for i in selected:self.selectionModel().select(m.index(inv[i],0),QtCore.QItemSelectionModel.Select|QtCore.QItemSelectionModel.Rows)
  if current.isValid():self.selectionModel().setCurrentIndex(m.index(inv[current.row()],current.column()),QtCore.QItemSelectionModel.NoUpdate)
  self.viewport().update()
 def rowCount(self):return self.model().rowCount()
 def columnCount(self):return self.model().columnCount()
 def setRowCount(self,n):
  if n==0:self.model().setRowCount(0);self.rows=[];self.values=[];self.colors=[];self.checked=[];self.extra={}
 def setColumnCount(self,n):self.model().setColumnCount(n)
 def setHorizontalHeaderLabels(self,labels):self._headers=list(labels);self.model().setHorizontalHeaderLabels(labels)
 def horizontalHeaderItem(self,j):return self.model().horizontalHeaderItem(j)
 def item(self,i,j):return Cell(self,i,j) if 0<=i<len(self.rows) and 0<=j<self.columnCount() else None
 def currentRow(self):return self.currentIndex().row()
 def setCurrentCell(self,i,j):self.setCurrentIndex(self.model().index(i,j))
 def mousePressEvent(self,e):
  index=self.indexAt(e.position().toPoint())
  if e.button()==R.LeftButton and index.isValid() and index.column()==0 and not e.modifiers():
   cell=self.item(index.row(),0);cell.setCheckState(R.Unchecked if cell.checkState()==R.Checked else R.Checked);e.accept();return
  super().mousePressEvent(e)
 def mouseReleaseEvent(self,e):
  index=self.indexAt(e.position().toPoint())
  if e.button()==R.LeftButton and index.isValid() and index.column()==0 and not e.modifiers():e.accept();return
  super().mouseReleaseEvent(e)
