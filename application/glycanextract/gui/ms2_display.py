"""MS2 display controls; does not alter fragment matching or MS1 quantitation."""
from glycanextract.core.ion_labels import format_ion
from PySide6 import QtCore, QtGui, QtWidgets
import pyqtgraph as pg
import numpy as np

class MS2DisplayMixin:
    def _add_ms2_display_controls(self, layout):
        self.ms2_plot.getViewBox().sigRangeChanged.connect(self._layout_ms2_labels)
        self.ms2_peak_table=QtWidgets.QTableWidget(0,7)
        self.ms2_peak_table.setHorizontalHeaderLabels([self._t('Ion','离子名称'),'m/z',self._t('Theoretical m/z','理论 m/z'),self._t('Intensity','强度'),self._t('Relative %','相对强度 %'),'ppm',self._t('Ion family','离子类别')])
        self.ms2_peak_table.setEditTriggers(QtWidgets.QAbstractItemView.NoEditTriggers)
        self.ms2_peak_table.setSelectionBehavior(QtWidgets.QAbstractItemView.SelectRows)
        self.ms2_peak_table.setMinimumHeight(65);self.ms2_peak_table.setMaximumHeight(100)
        self.ms2_peak_table.setToolTip(self._t('Numeric plot labels are observed m/z; this table lists their ion identities.','图上的数字是实测 m/z；本表列出对应离子名称。'))
        layout.addWidget(self.ms2_peak_table,1)

    def _ms2_apply_y(self):
        if not hasattr(self,'_ms2_display_y') or not len(self._ms2_display_y):return
        self.ms2_plot.setYRange(0,100,padding=0)

    def _ms2_fit_all(self):
        if not hasattr(self,'_ms2_display_mz') or not len(self._ms2_display_mz):return
        lo=float(np.min(self._ms2_display_mz));hi=float(np.max(self._ms2_display_mz));pad=max((hi-lo)*.025,1.)
        self.ms2_plot.setXRange(max(0,lo-pad),hi+pad,padding=0)
        self._ms2_apply_y()

    def _ms2_focus_fragments(self):
        points=[x[0] for x in getattr(self,'_ms2_annotations',[])]
        if not points:return
        pad=max((max(points)-min(points))*.08,5.)
        self.ms2_plot.setXRange(max(0,min(points)-pad),max(points)+pad,padding=0)

    def _render_ms2_spectrum(self, item):
        s=item['scan'];self.ms2_plot.clear();self._style_plot(self.ms2_plot);self.ms2_plot.getViewBox().setLimits(minYRange=1e-12)
        self._ms2_annotations=[]
        maximum=float(np.max(s.intensity)) if len(s.intensity) else 0.
        factor=100./maximum if maximum>0 else 0.
        self._ms2_display_mz=np.asarray(s.mz);self._ms2_display_y=np.asarray(s.intensity)*factor
        self.ms2_plot.setLabel('bottom','m/z')
        self.ms2_plot.setLabel('left',self._t('Relative Abundance','相对丰度'),units='%')
        if len(s.mz):
            xx=np.repeat(s.mz,3);yy=np.column_stack([np.zeros(len(s.intensity)),self._ms2_display_y,np.zeros(len(s.intensity))]).ravel()
            self.ms2_plot.plot(xx,yy,pen=pg.mkPen('#345d85',width=1))
        fragments=item['fragments']
        self.ms2_peak_table.setRowCount(len(fragments));seen=set()
        for row,frag in enumerate(sorted(fragments,key=lambda x:x['observed_mz'])):
            mz=float(frag['observed_mz']);height=float(frag['intensity']);theory=frag.get('theoretical_mz',frag.get('target_mz'))
            ppm=frag.get('mass_error_ppm',frag.get('ppm_error'))
            if ppm is None and theory:ppm=(mz-float(theory))/float(theory)*1e6
            values=[format_ion(frag['name'],theory),f'{mz:.4f}',f'{float(theory):.4f}' if theory is not None else '',f'{height:.6g}',f"{float(frag.get('relative_intensity',height/maximum if maximum>0 else 0))*100:.3f}",f'{float(ppm):+.2f}' if ppm is not None else '']
            from glycanextract.core.diagnostics import ion_family
            values.append(frag.get('family') or ('RNA' if item.get('rna_evidence') else ion_family(frag['name'])))
            for col,value in enumerate(values):self.ms2_peak_table.setItem(row,col,QtWidgets.QTableWidgetItem(value))
            if mz in seen:continue
            seen.add(mz);display_height=height*factor
            self.ms2_plot.plot([mz,mz],[0,display_height],pen=pg.mkPen('#ff0000',width=1.6))
            label=pg.TextItem(f"{format_ion(frag['name'],theory).split(' [')[0]}\n{mz:.4f}",anchor=(.5,1),color='#ff0000');label.setFont(QtGui.QFont('Arial',9));label.setToolTip(f"{format_ion(frag['name'],theory)} | observed m/z {mz:.4f} | {height:.6g}")
            leader=pg.PlotCurveItem(pen=pg.mkPen('#c89b8d',width=.7))
            self.ms2_plot.addItem(label,ignoreBounds=True);self.ms2_plot.addItem(leader,ignoreBounds=True)
            self._ms2_annotations.append((mz,display_height,label,leader))
        self.ms2_peak_table.resizeColumnsToContents()
        self.ms2_plot.disableAutoRange()
        self._ms2_fit_all()
        QtCore.QTimer.singleShot(0,self._layout_ms2_labels)

    def _layout_ms2_labels(self,*args):
        if not getattr(self,'_ms2_annotations',None):return
        vb=self.ms2_plot.getViewBox();(xmin,xmax),(ymin,ymax)=vb.viewRange();width=max(vb.width(),1.)
        span=xmax-xmin;dy=ymax-ymin
        if span<=0 or dy<=0 or vb.height()<1:return
        occupied=[]
        for mz,height,label,leader in sorted(self._ms2_annotations,key=lambda x:x[0]):
            visible=xmin<=mz<=xmax;label.setVisible(visible);leader.setVisible(visible)
            if not visible:continue
            half=max(label.boundingRect().width()/2,25.)+4.;px=(mz-xmin)/span*width
            px=min(max(px,half),max(half,width-half))
            label_height=max(20.,label.boundingRect().height())
            # TextItem anchors at its bottom. Work in screen pixels so a
            # resize cannot make two annotations overlap in either direction.
            bottom=max(label_height+5.,(ymax-height)/dy*vb.height()-5.)
            bottom=min(bottom,max(vb.height()-3.,label_height+5.))
            for _ in range(len(occupied)+1):
                hits=[(other_bottom,other_height) for other,otherhalf,other_bottom,other_height in occupied
                      if abs(px-other)<half+otherhalf and
                      bottom-label_height<other_bottom+3. and bottom>other_bottom-other_height-3.]
                if not hits:break
                bottom=max(bottom,max(b+label_height+4. for b,_ in hits))
                if bottom>vb.height()-3.:
                    bottom=min(b-h-4. for b,h in hits)
                    if bottom<label_height+5.:bottom=label_height+5.
            occupied.append((px,half,bottom,label_height))
            target_y=ymax-bottom/vb.height()*dy
            x=xmin+px/width*span
            label.setPos(x,target_y)
            leader.setData([mz,x],[min(height,ymax),target_y-dy*.025])
