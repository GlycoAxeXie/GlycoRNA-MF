from pathlib import Path
import sys

def default_rna_library():
    root=Path(getattr(sys,'_MEIPASS',Path(__file__).resolve().parents[2]))
    return root/'glycan_libraries'/'Nucleoside.csv'
