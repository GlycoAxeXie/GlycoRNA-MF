"""Neutral free-glycan elemental formula calculated from monosaccharide residues.
H=Hex, N=HexNAc, F=Fuc, A=NeuAc, G=NeuGc, X=Xyl.
One H2O is added for the reducing terminus after summing residue formulae.
"""
import re

RESIDUES={
    'H':(6,10,0,5), 'N':(8,13,1,5), 'F':(6,10,0,4),
    'A':(11,17,1,8), 'G':(11,17,1,9), 'X':(5,8,0,4),
}
ATOMIC_MASS={'C':12.0,'H':1.00782503223,'N':14.00307400443,'O':15.99491461957}

def glycan_annotation(name):
    """Return (code, composition, subtype, formula, neutral mass) or None.
    Subtype is deliberately Unclassified: composition does not determine structure.
    """
    name=str(name).strip()
    m=re.fullmatch(r'(\d+)_(\d+)_(\d+)_(\d+)(?:_G(\d+))?(?:_X(\d+))?',name)
    if m:
        h,n,f,a,g,x=(int(v or 0) for v in m.groups())
    else:
        m=re.fullmatch(r'(\d)(\d)(\d)(\d)',name)
        if not m:return None
        h,n,f,a=map(int,m.groups());g=x=0
    counts={'H':h,'N':n,'F':f,'A':a,'G':g,'X':x}
    c,hyd,nit,o=0,2,0,1
    for key,q in counts.items():
        ec,eh,en,eo=RESIDUES[key]
        c+=ec*q;hyd+=eh*q;nit+=en*q;o+=eo*q
    atoms={'C':c,'H':hyd,'N':nit,'O':o}
    formula=''.join(f'{k}{v}' for k,v in atoms.items() if v)
    mass=sum(atoms[k]*ATOMIC_MASS[k] for k in atoms)
    composition=f'H{h}N{n}F{f}A{a}'+(f'G{g}' if g else '')+(f'X{x}' if x else '')
    return name.replace('_',''),composition,'Unclassified',formula,mass
