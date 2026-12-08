"""Read native candidate tables while preserving glyco-nucleoside evidence RTs."""
import csv

import pandas as pd


def read_candidates(path):
    with open(path, encoding='utf-8-sig', newline='') as stream:
        header = next(csv.reader(stream), [])
    # Evidence JSON retains the original float. The table must round-trip to
    # that same value for the scan ownership identity check.
    precision = 'round_trip' if 'glyconuc_scan_rt' in header else None
    return pd.read_csv(path, dtype={'code': str}, low_memory=False, float_precision=precision)
