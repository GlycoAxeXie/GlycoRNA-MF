"""Numeric result values shared by the desktop and headless export."""
import numpy as np
import pandas as pd


def glycan_integration_bounds(frame):
    """Use final reintegration limits, or the native quantitative envelope."""
    def number(key):
        return pd.to_numeric(frame.get(key, pd.Series(np.nan, index=frame.index)), errors='coerce')

    start, end = number('quant_rt_start'), number('quant_rt_end')
    repaired = frame.get('_final_boundary', pd.Series(False, index=frame.index)).eq(True)
    native = ~repaired & start.ge(0) & end.gt(start)
    return start.where(native, number('peak_start_rt')), end.where(native, number('peak_end_rt'))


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
