"""Subtype defaults only; manual GUI overrides retain priority."""
import csv
from pathlib import Path
PALETTE={'red':'#8B0000','green':'#006400','purple':'#4B0082','blue':'#00008B','orange':'#C05000'}
GLYCAN={'hm':'red','highmannose':'red','f':'green','fucosylated':'green','s':'purple','sialylated':'purple','fs':'blue','sialofucosylated':'blue','un':'orange','undecorated':'orange'}
RNA={'A':'red','U':'green','C':'purple','G':'blue','Y':'orange'}
_cache={}
def _norm(v):return str(v).strip().lower().replace('-','').replace('_','').replace(' ','')
def _text(v):return '' if v is None or str(v).lower()=='nan' else str(v).strip()
def default_subtype_color(row,library_path=None):
    """Return None for unknown subtype so existing feature palette is preserved."""
    lookup={};is_rna=_text(row.get('instrument_mode','')).upper()=='RNA'
    if library_path and Path(library_path).is_file():
        path=Path(library_path);key=(str(path.resolve()),path.stat().st_mtime_ns)
        if key not in _cache:
            with path.open(encoding='utf-8-sig',newline='') as f:
                reader=csv.DictReader(f);fields={x.strip().casefold():x for x in reader.fieldnames or []}
                rna='rna code' in fields;code=fields.get('rna code' if rna else 'glycan code');sub=fields.get('rna subtype' if rna else 'glycan subtype')
                rows={_text(r.get(code)): _text(r.get(sub)) for r in reader} if code and sub else {}
            _cache[key]=(rna,rows)
        library_rna,lookup=_cache[key];is_rna=is_rna or library_rna
    subtype=lookup.get(_text(row.get('code','')),'')
    if not subtype:
        for key in (('rna_subtype','RNA Subtype') if is_rna else ('glycan_subtype','Glycan Subtype','description')):
            subtype=_text(row.get(key,''))
            if subtype:break
    color=RNA.get(subtype.upper()) if is_rna else GLYCAN.get(_norm(subtype))
    return PALETTE[color] if color else None
