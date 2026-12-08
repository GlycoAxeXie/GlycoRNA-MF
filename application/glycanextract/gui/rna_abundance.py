"""Five-column RNA abundance, relative to a same-sample reference nucleoside."""
import numpy as np
import pandas as pd
from glycanextract.core.rna_rules import primary_subtype

COLUMNS=('Sample','RNA Code','RNA Subtype','Scan Time (min)','Relative Abundance (%)')
REFERENCES=('A','U','G','C','Y')


def rna_peak_abundance(final):
    if 'RNA Assignment Status' in final:
        final=final.loc[final['RNA Assignment Status'].eq('Assigned')].copy()
    if final.empty:
        return pd.DataFrame(columns=COLUMNS)
    df=final[['Sample','RNA Code','RNA Subtype','Scan Time (min)','Peak Area','Height','MS2 Matched Scans']].copy()
    df['RNA Subtype']=df['RNA Subtype'].map(primary_subtype)
    for name in ('Peak Area','Height','MS2 Matched Scans'):
        df[name]=pd.to_numeric(df[name],errors='coerce')
    df=df.loc[df['Peak Area'].gt(0)&df['MS2 Matched Scans'].gt(0)&~df['RNA Code'].str.contains(r'Candidate|Unresolved|Ambiguous',regex=True)].copy()
    refs=df['RNA Code'].isin(REFERENCES)
    selected=df.loc[refs & df['MS2 Matched Scans'].gt(0) & df['Peak Area'].gt(0)].sort_values(
        ['Height','Peak Area'],ascending=False,kind='stable').drop_duplicates(['Sample','RNA Code'])
    reference={(r.Sample,r['RNA Code']):float(r['Peak Area']) for _,r in selected.iterrows()}
    # Only one reference row per nucleoside; modified independent peaks remain.
    pool=pd.concat([df.loc[~refs],selected],ignore_index=True)
    ratios=[]
    for _,r in pool.iterrows():
        denominator=reference.get((r.Sample,r['RNA Subtype']))
        ratios.append(float(r['Peak Area'])/denominator*100 if denominator and denominator>0 else np.nan)
    output=pool[['Sample','RNA Code','RNA Subtype','Scan Time (min)']].copy()
    output['Relative Abundance (%)']=ratios
    return output.loc[:,list(COLUMNS)]


def write_rna_abundance(table,path,append=False):
    if tuple(table.columns)!=COLUMNS:
        raise ValueError('RNA abundance must use the confirmed five-column schema')
    output=table.copy()
    # Numeric significant digits prevent a small positive result becoming 0.00.
    # A genuinely absent reference is missing data, never a fabricated zero.
    output[COLUMNS[-1]]=pd.to_numeric(output[COLUMNS[-1]],errors='coerce').map(
        lambda v:format(v,'.10g') if pd.notna(v) else 'NA')
    output.to_csv(path,index=False,encoding='utf-8' if append else 'utf-8-sig',mode='a' if append else 'w',header=not append)
