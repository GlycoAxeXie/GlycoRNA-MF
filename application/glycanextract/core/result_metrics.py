"""Numeric result values shared by the desktop and headless export."""
import numpy as np
import pandas as pd


def metric_values(df, name):
    def number(key):
        return (pd.to_numeric(df[key],errors='coerce').replace([np.inf,-np.inf],np.nan)
                if key in df else pd.Series(0.,index=df.index))
    if name=='height':
        values=number('height') if 'height' in df else number('quant_height')
    elif name=='peak_area':
        values=number('peak_area') if 'peak_area' in df else number('area')
    else:
        values=number(name)
    return values.fillna(0.).clip(lower=0.)
