"""Annotation-only neutral base formula after loss of C5H8O4 ribose."""
import re

RIBOSE_LOSS={'C':5,'H':8,'O':4}


def deribosylated_formula(nucleoside_formula):
    text=str(nucleoside_formula).strip()
    tokens=list(re.finditer(r'([A-Z][a-z]?)(\d*)',text))
    if not tokens or ''.join(m.group(0) for m in tokens)!=text:
        return ''
    atoms={}
    for match in tokens:
        element,count=match.groups();atoms[element]=atoms.get(element,0)+int(count or 1)
    for element,count in RIBOSE_LOSS.items():
        atoms[element]=atoms.get(element,0)-count
    if any(amount<0 for amount in atoms.values()):return ''
    return ''.join(element+(str(amount) if amount!=1 else '')
                   for element,amount in atoms.items() if amount>0)
