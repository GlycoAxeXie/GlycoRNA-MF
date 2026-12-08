"""Subtype bar charts strictly from an existing native Abundance CSV.

No Final table, library, volume aggregation or normalization is used here.
"""
from pathlib import Path
import hashlib
import colorsys
import math
import textwrap
import numpy as np
import pandas as pd
from .composition_heatmap import SVG,write_tiff

SUBTYPE_COLORS={'High-mannose':'#4c78a8','Undecorated':'#72b7b2','Fucosylated':'#e3bd48','Sialylated':'#dd9650','Sialofucosylated':'#ac79a8'}

def stable_color(label):
    if label in SUBTYPE_COLORS:return SUBTYPE_COLORS[label]
    hue=int(hashlib.sha256(str(label).encode('utf-8')).hexdigest()[:8],16)/0xffffffff
    return '#'+''.join(f'{round(x*255):02x}' for x in colorsys.hls_to_rgb(hue,.53,.43))

def read_abundance(path):
    """Read the approved wide Subtype + sample (%) schema, preserving NA."""
    table=pd.read_csv(path,encoding='utf-8-sig',keep_default_na=False)
    if len(table.columns)<2 or table.columns[0]!='Subtype':
        raise ValueError('Select a native Subtype Abundance CSV (Subtype, Sample (%), ...). RNA per-peak reference ratios cannot be aggregated by this visualization.')
    labels=table['Subtype'].astype(str)
    if labels.str.strip().eq('').any() or labels.duplicated().any():raise ValueError('Subtype names must be nonempty and unique.')
    if not all(str(c).endswith(' (%)') for c in table.columns[1:]):raise ValueError('Sample column names must end with " (%)".')
    samples=[str(c).removesuffix(' (%)') for c in table.columns[1:]]
    if len(set(samples))!=len(samples):raise ValueError('Sample names must be unique.')
    values=table.iloc[:,1:].replace({'':np.nan,'NA':np.nan,'N/A':np.nan,'NaN':np.nan,'nan':np.nan})
    values=values.apply(pd.to_numeric,errors='raise').astype(float)
    finite=values.to_numpy();present=finite[np.isfinite(finite)]
    if np.isinf(finite).any() or (present<0).any():raise ValueError('Abundance must be non-negative, finite, or missing (NA).')
    values.index=pd.Index(labels,name='Subtype');values.columns=samples
    if values.empty:raise ValueError('No Subtype rows in this Abundance CSV.')
    return values

def to_svg(csv_path):
    data=read_abundance(csv_path);nsub,nsamp=data.shape;grouped=nsamp>1
    groupw=max(136,nsamp*49);left=90;plotw=nsub*groupw;width=max(720,left+plotw+35)
    palette=['#4c78a8','#dd9650','#72b7b2','#ac79a8','#e3bd48','#78a66b','#bd6c6d','#8c7e6a']
    colors={s:(palette[i] if i<len(palette) else stable_color('sample:'+s)) for i,s in enumerate(sorted(data.columns))}
    legend=[]
    if grouped:
        x=left;y=90;rowheight=0
        for sample in data.columns:
            lines=textwrap.wrap(str(sample),width=35,break_long_words=True,break_on_hyphens=False) or ['']
            entryw=min(width-left-24,max(160,max(map(len,lines))*8+32))
            if x+entryw>width-24:
                x=left;y+=rowheight;rowheight=0
            hh=max(35,len(lines)*18+12);rowheight=max(rowheight,hh);legend.append((x,y,sample,lines,hh));x+=entryw+16
        padding=max([len(f'{float(v):.10g}%')*7+20 for v in data.to_numpy().ravel() if pd.notna(v)] or [40])
        top=max(y+hh for x,y,s,l,hh in legend)+max(40,padding)
    else:top=95+max(1,len(textwrap.wrap(str(data.columns[0]),width=max(24,int((width-left-24)/8)),break_long_words=True,break_on_hyphens=False)))*18
    label_lines=[textwrap.wrap(str(c),width=max(12,int(groupw/8)),break_long_words=True,break_on_hyphens=False) or [''] for c in data.index]
    plotheight=350;bottom=top+plotheight;height=bottom+max(map(len,label_lines))*19+90
    title='Subtype Relative Abundance Comparison' if grouped else 'Subtype Relative Abundance'
    svg=SVG(width,height,title)
    if not grouped:svg.wrapped(left,75,str(data.columns[0]),max(24,int((width-left-24)/8)),14)
    for x,y,sample,ls,hh in legend:
        svg.rect(x,y-13,14,14,colors[sample])
        for k,t in enumerate(ls):svg.text(x+21,y+k*18,t,12)
    finite=data.to_numpy();present=finite[np.isfinite(finite)];maximum=max(1.,math.ceil((float(present.max()) if len(present) else 0.)/10)*10)
    ymax=maximum*1.18
    for t in np.linspace(0,maximum,6):
        yy=bottom-t/ymax*plotheight;svg.line(left-5,yy,left,yy);svg.text(left-12,yy+4,f'{t:g}',12,'end')
    svg.line(left,top,left,bottom);svg.line(left,bottom,left+plotw,bottom)
    svg.text(24,top+plotheight/2,'Relative abundance (%)',14,'middle',transform=f'rotate(-90 24 {top+plotheight/2})')
    barw=min(49,groupw*.78/nsamp);slotw=barw*.85
    for i,(subtype,values) in enumerate(data.iterrows()):
        center=left+(i+.5)*groupw
        for j,(sample,v) in enumerate(values.items()):
            x=center-nsamp*barw/2+j*barw
            if pd.isna(v):
                svg.text(x+slotw/2,bottom-10,'NA',12,'middle');continue
            h=float(v)/ymax*plotheight;yy=bottom-h;c=colors[sample] if grouped else stable_color(subtype)
            svg.rect(x,yy,slotw,h,c,data_subtype=subtype,data_sample=sample,data_value=repr(float(v)),id=f'bar-{i}-{j}')
            label=f'{float(v):.10g}%'
            if grouped:
                lx=x+slotw/2+4;ly=yy-9
                svg.text(lx,ly,label,12,transform=f'rotate(-90 {lx} {ly})')
            else:svg.text(x+slotw/2,yy-9,label,12,'middle')
        for k,t in enumerate(label_lines[i]):svg.text(center,bottom+27+k*19,t,13,'middle')
    svg.text(left+plotw/2,height-23,'Subtype',14,'middle')
    return svg.finish({'kind':'subtype-bar','source_csv':Path(csv_path).name,'subtypes':list(data.index),'samples':list(data.columns),'missing_values':'NA; no bar; never converted to zero','normalization':'none'})

def default_stem(csv_path):
    data=read_abundance(csv_path)
    if len(data.columns)>1:return 'AllSamples_Subtype_Comparison'
    import re
    name=re.sub(r'[<>:"/\\|?*\x00-\x1f]','_',str(data.columns[0])).strip('. ') or 'Sample'
    return name+'_Subtype_Abundance_BarChart'

def export_barplot(csv_path,path):
    path=Path(path);svg=to_svg(csv_path)
    if path.suffix.lower()=='.svg':path.write_text(svg,encoding='utf-8')
    elif path.suffix.lower() in ('.tif','.tiff'):write_tiff(svg,path)
    else:raise ValueError('Choose SVG or TIFF.')
    return path
