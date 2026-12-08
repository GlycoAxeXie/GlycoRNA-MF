"""Glyco-nucleoside tables and column-compatible research exchange tables.

External tools calculate their own MS2 areas and coverage. Missing analogous
quantities remain empty; GE's native MS1 Volume is never relabelled as MS2 AUC.
"""
import pandas as pd
import numpy as np

NATIVE_COLUMNS=('Sample','Feature #','Glyco-nucleoside Name','Formula','Neutral Mass',
    'RT (min)','RT Start (min)','RT End (min)','Charge State',
    'Theoretical m/z','Observed m/z','Mass Error (PPM)','Height','Height (%)',
    'Volume','Volume (%)','Peak Area','Peak Area (%)','MS1 Score',
    'Isotope Distribution Score','RNA Diagnostic Ions','Glycan Diagnostic Ions')

GLYCANDIA_COLUMNS=('Cpd-AddOnMass','Note','RT','m/z','charge','Height(MS1)',
    'Height(MS2)','Matched Counts','Cov. Sequence','Cov. Int')
NUMO_COLUMNS=('Cpd','Note','RT','mz','Height_MS1','Relative_Height_MS1',
    'Height_MS2','Relative_Height_MS2','Area_MS1','Relative_AREA_MS1',
    'Area_MS2','Relative_AREA_MS2','Matched_Counts')


def build_final(df,sample,library):
    from glycanextract.core.glyco_nucleoside import load_library,confirmed
    entries={x['name']:x for x in load_library(library)}
    df=confirmed(df)
    if df.empty:return pd.DataFrame(columns=NATIVE_COLUMNS)
    def column(name,default=0):return pd.to_numeric(df[name],errors='coerce').fillna(default).clip(lower=0) if name in df else pd.Series(default,index=df.index)
    values={key:column(key) for key in ('height','volume','peak_area')}
    out=pd.DataFrame(index=df.index)
    out['Sample']=sample;out['Feature #']=df['feature_id'].to_numpy()
    out['Glyco-nucleoside Name']=df['code'].astype(str).to_numpy()
    out['Formula']=df['code'].map(lambda x:entries[str(x)]['formula']).to_numpy()
    out['Neutral Mass']=df['code'].map(lambda x:entries[str(x)]['mass']).to_numpy()
    for title,key in [('RT (min)','rt'),('RT Start (min)','quant_rt_start'),
                      ('RT End (min)','quant_rt_end'),('Charge State','charge'),
                      ('Theoretical m/z','theoretical_mz'),('Observed m/z','observed_mz'),
                      ('Mass Error (PPM)','ppm')]:out[title]=df[key].to_numpy()
    for key,label in [('height','Height'),('volume','Volume'),('peak_area','Peak Area')]:
        out[label]=values[key].to_numpy();total=values[key].sum()
        out[label+' (%)']=(values[key]/total*100 if total>0 else values[key]*0).to_numpy()
    out['MS1 Score']=df['score'].to_numpy()
    out['Isotope Distribution Score']=pd.to_numeric(df.get('isotope_pattern_score',pd.Series(np.nan,index=df.index)),errors='coerce').to_numpy()
    out['RNA Diagnostic Ions']=df['glyconuc_rna_hits'].fillna('').astype(str).to_numpy()
    out['Glycan Diagnostic Ions']=df['glyconuc_glycan_hits'].fillna('').astype(str).to_numpy()
    return out.loc[:,NATIVE_COLUMNS].reset_index(drop=True)


def abundance(native):
    if native.empty:return pd.DataFrame(columns=('Sample','Glyco-nucleoside Name','Height (%)','Volume (%)','Peak Area (%)'))
    totals=native.groupby(['Sample','Glyco-nucleoside Name'],as_index=False)[['Height','Volume','Peak Area']].sum()
    for metric in ('Height','Volume','Peak Area'):
        denom=totals.groupby('Sample')[metric].transform('sum')
        totals[metric+' (%)']=(totals[metric]/denom.where(denom>0,1)*100).where(denom>0,0)
    return totals[['Sample','Glyco-nucleoside Name','Height (%)','Volume (%)','Peak Area (%)']]


def exchange(native,kind):
    """Export official column names; unavailable MS2 AUC/coverage stays blank."""
    if kind=='glycandia':
        out=pd.DataFrame(columns=GLYCANDIA_COLUMNS,index=native.index)
        for dst,src in [('Cpd-AddOnMass','Glyco-nucleoside Name'),('Note','Formula'),
                        ('RT','RT (min)'),('m/z','Observed m/z'),('charge','Charge State'),
                        ('Height(MS1)','Height')]:out[dst]=native[src].to_numpy()
        out['Matched Counts']=(
            native['RNA Diagnostic Ions'].fillna('').astype(str).ne('') &
            native['Glycan Diagnostic Ions'].fillna('').astype(str).ne('')
        ).astype(int).to_numpy()
        return out
    if kind=='numo':
        out=pd.DataFrame(columns=NUMO_COLUMNS,index=native.index)
        for dst,src in [('Cpd','Glyco-nucleoside Name'),('Note','Formula'),
                        ('RT','RT (min)'),('mz','Observed m/z'),('Height_MS1','Height'),
                        ('Area_MS1','Peak Area')]:out[dst]=native[src].to_numpy()
        out['Cpd']=(native['Glyco-nucleoside Name'].astype(str)+'('+native['Feature #'].astype(str)+')').to_numpy()
        out['Matched_Counts']=(
            native['RNA Diagnostic Ions'].fillna('').astype(str).ne('') &
            native['Glycan Diagnostic Ions'].fillna('').astype(str).ne('')
        ).astype(int).to_numpy()
        return out
    raise ValueError(f'Unknown exchange format: {kind}')
