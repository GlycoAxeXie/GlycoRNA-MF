"""Canonical display labels for glycan diagnostic fragments (display only)."""
import re

ION_LABELS = {
    138.05495: 'HexNAc', 144.06552: 'HexNAc', 163.06010: 'Hex',
    168.06552: 'HexNAc-2H2O', 186.07608: 'HexNAc-H2O',
    204.08665: 'HexNAc', 366.13947: 'Hex-HexNAc',
    274.09213: 'NeuAc-H2O', 292.10269: 'NeuAc',
    528.19230: 'Hex2-HexNAc', 350.14456: 'Fuc-HexNAc',
    407.16600: 'HexNAc2', 308.09761: 'NeuGc',
    290.08705: 'NeuGc-H2O', 657.23489: 'Hex-HexNAc-NeuAc',
}
LEGACY = {
    'HexNAc marker 144':144.06552, 'HexNAc 144':144.06552,
    'HexNAc 138':138.05495, 'HexNAc 204':204.08665,
    'Hex 163':163.06010, 'HexNAc2 407':407.16600,
    'Hex2-HexNAc 528':528.19230,
    'Hex+HexNAc':366.13947, 'Hex+HexNAc+NeuAc':657.23489,
    'Fuc-HexNAc 350':350.14456, 'NeuAc 292':292.10269,
    'NeuGc 308':308.09761,
}
for mass,name in ION_LABELS.items():
    LEGACY.setdefault(name,mass)

def format_ion(name, mz=None):
    """Always NAME [THEORETICAL_MZ]; never change the mass or matching rule."""
    label=str(name).strip()
    found=re.match(r'^(.*?)\s*\[([0-9]+(?:\.[0-9]+)?)\]$',label)
    if found:
        label=found.group(1).strip()
        if mz is None: mz=float(found.group(2))
    if mz is None: mz=LEGACY.get(label)
    if mz is None:return label  # Preserve unknown ions instead of inventing a mass.
    mass=float(mz)
    canonical=next((name for target,name in ION_LABELS.items() if abs(target-mass)<0.001),label)
    return f'{canonical} [{mass:.4f}]'

def format_ion_list(value):
    if value is None:return ''
    try:
        import pandas as pd
        if pd.isna(value):return ''
    except (ImportError,TypeError,ValueError):pass
    return '; '.join(format_ion(i) for i in re.split(r'\s*;\s*|\s*,\s*',str(value)) if i.strip())
