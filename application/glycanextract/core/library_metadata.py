"""Preserve user Input fields using the same code key as the MS1 engine."""
import csv

GLYCAN_COLUMNS = ('Glycan Code', 'Glycan Composition', 'Glycan Subtype',
                  'Glycan Formula', 'Neutral Mass')


def feature_code(value):
    # pipeline.load_library historically removes separators from Glycan Code.
    return str(value).strip().replace('_', '')


def read_glycan_metadata(path):
    with open(path, encoding='utf-8-sig', newline='') as stream:
        reader = csv.DictReader(stream)
        headings={str(key).strip().casefold():key for key in (reader.fieldnames or ())}
        if not all(key.casefold() in headings for key in GLYCAN_COLUMNS):
            return {}
        result = {}
        for number, row in enumerate(reader, 2):
            code = feature_code(row[headings['glycan code']])
            if not code:
                continue
            if code in result and result[code] != row:
                raise ValueError(f'Library rows map to the same Feature Code: {code} (row {number})')
            result[code] = {key: str(row.get(headings.get(key.casefold()), '') or '').strip()
                            for key in GLYCAN_COLUMNS + ('Additional',)}
        return result
