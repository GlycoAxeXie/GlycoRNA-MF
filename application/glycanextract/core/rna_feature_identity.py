"""Consolidate repeated RNA hypotheses for one finalized quantitative peak.

Never adds Volumes or changes an integrator. Different RNA codes, charge states,
apex scans and boundaries remain distinct. Raw candidate tables are retained.
"""
import math
import pandas as pd

def consolidate_rna_quant_features(df):
    if df.attrs.get('rna_quant_consolidated'):return df.copy()
    required={'code','charge','rt','observed_mz','quant_apex_rt','quant_rt_start','quant_rt_end'}
    if df.empty or not required.issubset(df.columns):return df.copy()
    groups={};keep=[]
    for index,row in df.iterrows():
        apex=float(row.quant_apex_rt);start=float(row.quant_rt_start);end=float(row.quant_rt_end);mz=float(row.observed_mz)
        if not all(math.isfinite(x) for x in (apex,start,end,mz)) or not (0<start<=apex<=end and end>start and mz>0):
            keep.append(index);continue
        origin=tuple(str(row.get(k,'')) for k in ('source_file','Sample'))
        key=origin+(str(row.code),int(row.charge),str(row.get('rna_lobe_id','')),apex,start,end)
        groups.setdefault(key,[]).append((index,row))
    for members in groups.values():
        def quality(item):
            index,row=item
            score=float(row.get('score',0));ppm=float(row.get('ppm',float('inf')))
            metrics=[row.get('_display_height',row.get('height',row.get('quant_height',0))),row.get('_display_volume',row.get('volume',0)),row.get('_display_peak_area',row.get('peak_area',0))]
            valid=all(pd.notna(v) and math.isfinite(float(v)) and float(v)>0 for v in metrics)
            return (not valid,-score if math.isfinite(score) else 0,abs(float(row.rt)-float(row.quant_apex_rt)),abs(ppm),index)
        representatives=[]
        for index,row in sorted(members,key=quality):
            tolerance=float(row.get('extraction_ppm',10))
            if not math.isfinite(tolerance) or tolerance<=0:tolerance=10.
            duplicate=False
            for _,other in representatives:
                other_tol=float(other.get('extraction_ppm',10))
                if not math.isfinite(other_tol) or other_tol<=0:other_tol=10.
                if abs(float(row.observed_mz)-float(other.observed_mz))/float(other.observed_mz)*1e6<=min(tolerance,other_tol):
                    duplicate=True;break
            if not duplicate:representatives.append((index,row));keep.append(index)
    chosen=set(keep)
    result=df.loc[[i for i in df.index if i in chosen]].copy()
    result.attrs['rna_quant_consolidated']=True
    result.attrs['rna_quant_duplicate_rows_removed']=len(df)-len(result)
    return result
