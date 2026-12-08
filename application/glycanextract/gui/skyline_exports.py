"""Skyline small-molecule transition lists from filtered native result tables.

No identification, integration or abundance settings are changed by this adapter.
"""
import math
import re
import pandas as pd

SKYLINE_COLUMNS = ('Molecule List Name', 'Precursor Name', 'Precursor m/z',
                   'Precursor Charge', 'Explicit Retention Time',
                   'Explicit Retention Time Window', 'Product Name',
                   'Product m/z', 'Product Charge')


def _number(value):
    try:
        value = float(value)
        return value if math.isfinite(value) else None
    except (TypeError, ValueError):
        return None


def build_skyline_table(native):
    """Emit one precursor row plus supported positive diagnostic transitions.

    m/z and signed charge specify the ions without assuming a chemical adduct.
    Separate sample/feature names preserve RT isomers and multiple input files.
    Skyline RT windows are symmetric full widths, enclosing both native bounds.
    """
    if native.empty:
        return pd.DataFrame(columns=SKYLINE_COLUMNS)
    if 'RNA Code' in native:
        code, rt, start, end = 'RNA Code', 'Scan Time (min)', 'Scan Start (min)', 'Scan End (min)'
        diagnostics = ('RNA Diagnostic Ions',)
    elif 'Glycan Code' in native:
        code, rt, start, end = 'Glycan Code', 'Scan Time (min)', 'Scan Start (min)', 'Scan End (min)'
        diagnostics = ('Glycan Diagnostic Ions', 'Neu5Ac Diagnostic Ions', 'Neu5Gc Diagnostic Ions')
    elif 'Glyco-nucleoside Name' in native:
        code, rt, start, end = 'Glyco-nucleoside Name', 'RT (min)', 'RT Start (min)', 'RT End (min)'
        diagnostics = ('RNA Diagnostic Ions', 'Glycan Diagnostic Ions')
    else:
        raise ValueError('Skyline export requires a native Glycan, RNA or Glyco-nucleoside result table.')
    output = []
    for index, row in native.iterrows():
        status = row.get('Detection Status', '')
        if pd.notna(status) and str(status).strip() not in ('', 'Detected'):
            continue
        label = str(row.get(code, '')).strip()
        mz = _number(row.get('Theoretical m/z'))
        if mz is None or mz <= 0:
            mz = _number(row.get('Observed m/z'))
        charge = _number(row.get('Charge State'))
        apex = _number(row.get(rt))
        if (not label or label.lower() == 'nan' or mz is None or mz <= 0 or
                charge is None or charge == 0 or not charge.is_integer() or apex is None or apex < 0):
            raise ValueError('Invalid precursor m/z, charge, name or RT in Skyline export row %s.' % index)
        lo, hi = _number(row.get(start)), _number(row.get(end))
        window = (2 * max(apex - lo, hi - apex)
                  if lo is not None and hi is not None and 0 <= lo <= apex <= hi and hi > lo else None)
        sample = row.get('Sample', 'GlycoRNA-MF')
        sample = 'GlycoRNA-MF' if pd.isna(sample) or not str(sample).strip() else str(sample)
        feature = row.get('Feature #', index)
        feature = index if pd.isna(feature) else feature
        if isinstance(feature, (int, float)) and float(feature).is_integer():
            feature = int(feature)
        base = {'Molecule List Name': sample,
                'Precursor Name': '%s | Feature %s' % (label, feature),
                'Precursor m/z': mz, 'Precursor Charge': int(charge),
                'Explicit Retention Time': apex, 'Explicit Retention Time Window': window}
        output.append(dict(base))
        # These native diagnostic lists describe singly charged positive ions.
        # Do not infer products from compositions or synthesize missing evidence.
        products = set()
        if charge > 0:
            for field in diagnostics:
                value = row.get(field, '')
                if pd.isna(value):
                    continue
                for match in re.finditer(r'([^;\n]*?)\[\s*(\d+(?:\.\d+)?)\s*\]', str(value)):
                    product = _number(match.group(2))
                    if product is None or product <= 0 or product in products:
                        continue
                    products.add(product)
                    output.append(dict(base, **{'Product Name': match.group(1).strip() or 'Product',
                                                'Product m/z': product, 'Product Charge': 1}))
    return pd.DataFrame(output, columns=SKYLINE_COLUMNS)


def write_skyline_csv(native, path):
    build_skyline_table(native).to_csv(path, index=False, encoding='utf-8-sig', float_format='%.10g')
