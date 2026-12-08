"""Lossless Glycan/RNA CSV editing; bundled files are never write targets."""
import csv
import math
import os
import tempfile
from pathlib import Path
from .library_metadata import GLYCAN_COLUMNS, feature_code

RNA_COLUMNS = ('RNA Code', 'RNA Composition', 'RNA Subtype', 'RNA Formula',
               'Neutral Mass', 'Product Formula', 'Product m/z')


def columns(mode):
    return tuple(RNA_COLUMNS if mode == 'RNA' else GLYCAN_COLUMNS) + ('Additional',)


def read_editable(path, mode='Glycan'):
    with open(path, encoding='utf-8-sig', newline='') as handle:
        reader = csv.DictReader(handle)
        required = columns(mode)[:-1]
        headings={str(key).strip().casefold():key for key in (reader.fieldnames or ())}
        if not all(key.casefold() in headings for key in required):
            raise ValueError('Input library is missing: ' + ', '.join(key for key in required if key.casefold() not in headings))
        return [{key: str(row.get(headings.get(key.casefold()), '') or '').strip() for key in columns(mode)}
                for row in reader]


def validate_entries(rows, mode='Glycan'):
    if not rows:raise ValueError('Library has no entries')
    from .additional_search import parse_additional
    cols = columns(mode);cleaned=[];seen=set()
    for line, source in enumerate(rows, 1):
        row = {key: str(source.get(key, '') or '').strip() for key in cols}
        code = row[cols[0]]
        if not code or feature_code(code) in seen:
            raise ValueError(f'Row {line}: missing or duplicate Code')
        seen.add(feature_code(code))
        for key in cols[1:5]:
            if not row[key]:raise ValueError(f'Row {line}: {key} is required')
        try:mass=float(row['Neutral Mass'])
        except ValueError:raise ValueError(f'Row {line}: invalid Neutral Mass') from None
        if not math.isfinite(mass) or mass<=0:raise ValueError(f'Row {line}: invalid Neutral Mass')
        if mode=='RNA':
            for key in ('Product Formula','Product m/z'):
                if not row[key]:raise ValueError(f'Row {line}: {key} is required')
            try:
                if float(row['Product m/z'])<=0:raise ValueError()
            except ValueError:raise ValueError(f'Row {line}: invalid Product m/z') from None
        if row['Additional']:parse_additional(row['Additional'],mode=mode)
        cleaned.append(row)
    return cleaned


def write_editable(path, rows, mode='Glycan'):
    cleaned=validate_entries(rows,mode);path=Path(path)
    if path.suffix.lower()!='.csv':raise ValueError('Save as CSV')
    path.parent.mkdir(parents=True,exist_ok=True)
    fd,temporary=tempfile.mkstemp(prefix='.glycanextract_',dir=str(path.parent))
    try:
        with os.fdopen(fd,'w',encoding='utf-8-sig',newline='') as handle:
            writer=csv.DictWriter(handle,fieldnames=columns(mode));writer.writeheader();writer.writerows(cleaned)
        os.replace(temporary,path)
    finally:
        if os.path.exists(temporary):os.unlink(temporary)
    return len(cleaned)
