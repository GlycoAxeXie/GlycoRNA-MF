"""Composition Volume abundance matrix and dependency-free SVG rendering."""
import html
import pandas as pd


def abundance_matrix(table):
    required=('Sample','Glycan Composition','Volume')
    if any(col not in table for col in required):
        raise ValueError('Final result requires Sample, Glycan Composition and Volume')
    src=table.loc[:,required].copy()
    src['Volume']=pd.to_numeric(src['Volume'],errors='coerce').fillna(0.).clip(lower=0.)
    src=src[(src['Volume']>0)&src['Glycan Composition'].notna()&
            src['Glycan Composition'].astype(str).str.strip().ne('')]
    if src.empty:return pd.DataFrame()
    sums=src.groupby(['Glycan Composition','Sample'],sort=True)['Volume'].sum().unstack(fill_value=0.)
    totals=sums.sum(axis=0)
    return sums.div(totals.where(totals>0),axis=1).fillna(0.)*100.


# Visualization only. abundance_matrix above is intentionally byte-for-byte original.
import math
import textwrap
import json
from pathlib import Path
from xml.sax.saxutils import escape,quoteattr
import numpy as np

PHYSICAL_MM_PER_UNIT = .18
_STOPS = ((0.,(47,143,70)),(.25,(166,217,106)),(.5,(255,255,102)),(.75,(253,174,97)),(1.,(215,48,39)))

def color(value, maximum):
    if pd.isna(value):return 'url(#missing)'
    t=0. if maximum<=0 else min(1.,max(0.,float(value)/maximum))
    for (a,ca),(b,cb) in zip(_STOPS[:-1],_STOPS[1:]):
        if t<=b:
            q=(t-a)/(b-a)
            return '#'+''.join(f'{round(x+(y-x)*q):02x}' for x,y in zip(ca,cb))
    return '#d73027'

class SVG:
    def __init__(self,width,height,title):
        self.width,self.height=width,height
        self.parts=[f'<svg xmlns="http://www.w3.org/2000/svg" width="{width*PHYSICAL_MM_PER_UNIT:.6f}mm" height="{height*PHYSICAL_MM_PER_UNIT:.6f}mm" viewBox="0 0 {width} {height}" font-family="Arial" font-size="12">',
            '<defs><pattern id="missing" width="6" height="6" patternUnits="userSpaceOnUse"><rect width="6" height="6" fill="#e3e6e8"/><path d="M-1 1L1 -1 M0 6L6 0 M5 7L7 5" stroke="#9da5aa" stroke-width="1"/></pattern></defs>',
            '<rect width="100%" height="100%" fill="white"/>']
        self.text(24,34,title,21,bold=True)
    def text(self,x,y,value,size=12,anchor='start',fill='#263541',bold=False,**attrs):
        options=' '.join(f'{k.replace("_","-")}={quoteattr(str(v))}' for k,v in attrs.items())
        self.parts.append(f'<text x="{x}" y="{y}" font-size="{size}" text-anchor="{anchor}" fill="{fill}" font-weight="{"bold" if bold else "normal"}" {options}>{escape(str(value))}</text>')
    def rect(self,x,y,w,h,fill,**attrs):
        options=' '.join(f'{k.replace("_","-")}={quoteattr(str(v))}' for k,v in attrs.items())
        self.parts.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" fill="{fill}" {options}/>')
    def line(self,x1,y1,x2,y2,stroke='#35434c'):
        self.parts.append(f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{stroke}"/>')
    def wrapped(self,x,y,value,chars=32,size=12,leading=17):
        rows=textwrap.wrap(str(value),width=chars,break_long_words=True,break_on_hyphens=False) or ['']
        for k,row in enumerate(rows):self.text(x,y+k*leading,row,size)
        return len(rows)*leading
    def finish(self,metadata=None):
        if metadata is not None:self.parts.append('<metadata>'+escape(json.dumps(metadata,ensure_ascii=False))+'</metadata>')
        return ''.join(self.parts)+'</svg>'

def validate_matrix(matrix):
    if not isinstance(matrix,pd.DataFrame) or matrix.empty:raise ValueError('Composition matrix is empty.')
    if matrix.index.has_duplicates or matrix.columns.has_duplicates:raise ValueError('Composition and Sample labels must be unique.')
    if matrix.index.isna().any() or matrix.columns.isna().any():raise ValueError('Composition / Sample labels cannot be missing.')
    result=matrix.apply(pd.to_numeric,errors='raise').astype(float).copy()
    values=result.to_numpy()
    if np.isinf(values).any() or (values[np.isfinite(values)]<0).any():raise ValueError('Abundance must be finite, non-negative, or missing (NA).')
    return result

def sorted_matrix(matrix):
    result=validate_matrix(matrix)
    # Display ordering only: do not reorder or round the exported native matrix.
    means=result.mean(axis=1,skipna=True)
    order=sorted(range(len(result)),key=lambda i:(pd.isna(means.iloc[i]),-means.iloc[i] if pd.notna(means.iloc[i]) else 0,str(result.index[i])))
    return result.iloc[order]

def grid_shape(count):
    columns=math.ceil(math.sqrt(count));return math.ceil(count/columns),columns

def composition_mapping(matrix):
    ordered=sorted_matrix(matrix)
    if len(ordered.columns)!=1:raise ValueError('Number mapping is for a single sample.')
    return pd.DataFrame({'ID':range(1,len(ordered)+1),'Composition':ordered.index,'Sample':str(ordered.columns[0]),'Relative abundance (%)':ordered.iloc[:,0].to_numpy()})

def _maximum(matrix):
    vals=matrix.to_numpy();finite=vals[np.isfinite(vals)]
    return float(finite.max()) if len(finite) else 0.

def _legend(svg,x,y,maximum,width=260):
    svg.text(x,y,'Relative abundance (%)',13)
    for i in range(200):svg.rect(x+i*width/200,y+10,width/200+1,16,color(maximum*i/199,maximum))
    for q in [0,.25,.5,.75,1]:svg.text(x+q*width,y+43,f'{q*maximum:.4g}',12,'middle')
    svg.rect(x,y+57,15,15,color(0,maximum));svg.text(x+22,y+69,'Zero',12)
    svg.rect(x+95,y+57,15,15,'url(#missing)');svg.text(x+117,y+69,'Missing (NA)',12)

def _single(matrix):
    mapping=composition_mapping(matrix);n=len(mapping);rows,cols=grid_shape(n)
    # Keep every tile square and place a complete editable key next to it.
    names=[f'{int(r.ID)}  {r.Composition} — '+('NA' if pd.isna(getattr(r,'_4')) else f"{float(getattr(r,'_4')):.6g}%") for r in mapping.itertuples()]
    candidates=[]
    for tile in [46,52,60,68]:
        for keycols in range(1,min(16,n)+1):
            keyrows=math.ceil(n/keycols);chars=36;keyw=275
            heights=[]
            for rr in range(keyrows):
                entries=[names[c*keyrows+rr] for c in range(keycols) if c*keyrows+rr<n]
                heights.append(max(len(textwrap.wrap(t,width=chars,break_long_words=True,break_on_hyphens=False)) for t in entries)*16+8)
            w=48+cols*tile+32+keycols*keyw;h=max(174+rows*tile,130+sum(heights))
            candidates.append((abs(math.log(w/h))+.0000001*w*h,w,h,tile,keycols,keyrows,heights,keyw,chars))
    _,width,height,tile,keycols,keyrows,heights,keyw,chars=min(candidates)
    svg=SVG(width,height,'Single-sample Composition Abundance Heatmap')
    svg.wrapped(24,61,str(matrix.columns[0]),max(24,int((width-48)/7)),13)
    maximum=_maximum(matrix);_legend(svg,24,91,maximum,min(cols*tile-10,300))
    for i,row in enumerate(mapping.itertuples()):
        x=24+(i%cols)*tile;y=174+(i//cols)*tile;v=getattr(row,'_4')
        svg.rect(x,y,tile-2,tile-2,color(v,maximum),id=f'tile-{int(row.ID)}',data_composition=row.Composition,data_value='NA' if pd.isna(v) else repr(float(v)),stroke='white')
        svg.text(x+(tile-2)/2,y+tile/2+4,int(row.ID),13,'middle',fill='#17242c')
    keyx=24+cols*tile+32;svg.text(keyx,98,'ID / Composition / Relative abundance (%)',13,bold=True)
    offsets=np.cumsum([0]+heights[:-1]).tolist()
    for i,row in enumerate(mapping.itertuples()):
        x=keyx+(i//keyrows)*keyw;y=126+offsets[i%keyrows];v=getattr(row,'_4')
        svg.wrapped(x,y,names[i],chars,12,16)
    return svg.finish({'kind':'single-composition','rows':rows,'columns':cols,'compositions':n,'range':[0,maximum],'sample':str(matrix.columns[0])})

def _multi(ordered,maximum,page=None):
    names=[str(x) for x in ordered.index];ncols=len(ordered.columns)
    labelchars=48;labelw=360;cellw=130
    samplelines=[textwrap.wrap(str(x),width=17,break_long_words=True,break_on_hyphens=False) or [''] for x in ordered.columns]
    top=190+max(map(len,samplelines))*17;heights=[max(24,len(textwrap.wrap(n,width=labelchars,break_long_words=True,break_on_hyphens=False))*17+6) for n in names]
    width=max(720,40+labelw+ncols*cellw);height=top+sum(heights)+30
    title='Multi-sample Composition Abundance Heatmap'+(f' — page {page}' if page is not None else '')
    svg=SVG(width,height,title);_legend(svg,24,70,maximum,300)
    for c,ls in enumerate(samplelines):
        for k,lsline in enumerate(ls):svg.text(labelw+24+c*cellw+cellw/2,178+k*17,lsline,12,'middle')
    y=top
    for r,((name,values),hh) in enumerate(zip(ordered.iterrows(),heights)):
        svg.wrapped(24,y+17,name,labelchars,12,17)
        for c,v in enumerate(values):
            x=24+labelw+c*cellw
            svg.rect(x,y,cellw-2,hh-1,color(v,maximum),data_composition=name,data_sample=ordered.columns[c],data_value='NA' if pd.isna(v) else repr(float(v)))
            svg.text(x+(cellw-2)/2,y+hh/2+4,'NA' if pd.isna(v) else f'{float(v):.4g}%',12,'middle')
        y+=hh
    return svg.finish({'kind':'multi-composition','compositions':len(ordered),'samples':list(map(str,ordered.columns)),'range':[0,maximum],'page':page})

def to_svg(matrix):
    ordered=sorted_matrix(matrix)
    return _single(ordered) if len(ordered.columns)==1 else _multi(ordered,_maximum(ordered))

def paginated_svgs(matrix,page_rows=50):
    ordered=sorted_matrix(matrix)
    if len(ordered.columns)==1 or len(ordered)<=100:return []
    if page_rows<1:raise ValueError('page_rows must be positive')
    maximum=_maximum(ordered)
    return [_multi(ordered.iloc[i:i+page_rows],maximum,i//page_rows+1) for i in range(0,len(ordered),page_rows)]

def write_tiff(svg,path):
    """Render the vector at 600 dpi; never upscale a low-resolution raster."""
    from PySide6 import QtCore,QtGui
    from PySide6.QtSvg import QSvgRenderer
    import xml.etree.ElementTree as ET
    root=ET.fromstring(svg);box=list(map(float,root.attrib['viewBox'].split()));w,h=box[2:]
    width=max(1,round(w*PHYSICAL_MM_PER_UNIT/25.4*600));height=max(1,round(h*PHYSICAL_MM_PER_UNIT/25.4*600))
    renderer=QSvgRenderer(QtCore.QByteArray(svg.encode('utf-8')))
    if not renderer.isValid():raise ValueError('Invalid SVG.')
    image=QtGui.QImage(width,height,QtGui.QImage.Format_RGB888)
    if image.isNull():raise MemoryError('Full 600 dpi image exceeds available memory. Export SVG or paginated TIFF files.')
    image.fill(QtGui.QColor('white'));painter=QtGui.QPainter(image)
    try:renderer.render(painter)
    finally:painter.end()
    image.setDotsPerMeterX(round(600/.0254));image.setDotsPerMeterY(round(600/.0254))
    writer=QtGui.QImageWriter(str(path),b'tiff');writer.setCompression(1)  # Qt TIFF: lossless LZW
    if not writer.write(image):raise OSError('TIFF export failed: '+writer.errorString())

def export_heatmap(matrix,path):
    """Export full view, exact ID mapping and optional display-only pages."""
    path=Path(path);suffix=path.suffix.lower()
    if suffix not in ('.svg','.tif','.tiff'):raise ValueError('Choose SVG or TIFF.')
    validate_matrix(matrix);svg=to_svg(matrix)
    def write(content,destination):
        if suffix=='.svg':destination.write_text(content,encoding='utf-8')
        else:write_tiff(content,destination)
    write(svg,path);outputs=[path]
    if len(matrix.columns)==1:
        mapping=path.with_name(path.stem.removesuffix('_600dpi')+'_Composition_ID_Map.csv');composition_mapping(matrix).to_csv(mapping,index=False,encoding='utf-8-sig');outputs.append(mapping)
    for n,content in enumerate(paginated_svgs(matrix),1):
        dest=path.with_name(path.stem+f'_Page_{n:02d}'+suffix);write(content,dest);outputs.append(dest)
    return outputs
