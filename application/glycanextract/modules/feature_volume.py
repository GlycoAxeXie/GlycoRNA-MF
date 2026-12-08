"""Independent molecular-feature quantitation, calls unchanged core/quantitation.py."""
from ._common import parser,save_json

def quantify(mzml_path, features, ppm=10., max_isotope=8, charges=(1,2,3)):
    from glycanextract.core.quantitation import quantify_features
    return quantify_features(mzml_path,features,ppm=ppm,max_isotope=max_isotope,charges=tuple(charges))

def main():
    a=parser(__doc__);a.add_argument('--mzml');a.add_argument('--features',help='JSON list of detected features (rt, charge, theoretical_mz, observed_mz...)');a.add_argument('--output');x=a.parse_args()
    if x.self_test:
        from glycanextract.core.quantitation import quantify_features
        assert callable(quantify_features)
        print('Volume core import OK; real computation requires mzML and detected features');return
    if not x.mzml or not x.features:a.error('--mzml and --features required')
    import json
    from pathlib import Path
    rows=json.loads(Path(x.features).read_text(encoding='utf-8'));r=quantify(x.mzml,rows)
    print(json.dumps(r,indent=2,ensure_ascii=False,default=str)) if not x.output else save_json(x.output,r)
if __name__=='__main__':main()
