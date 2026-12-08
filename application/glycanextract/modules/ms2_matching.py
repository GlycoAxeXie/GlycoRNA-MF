"""Independent MS2 extraction/matching, preserving DDA/DIA rules."""
from ._common import parser

def match(mzml_path,rt,precursor_mz,mode='DDA',ppm=20.):
    from glycanextract.core.ms2 import read_ms2,match_feature
    scans=read_ms2(mzml_path)
    return match_feature(scans,rt,precursor_mz,mode=mode,precursor_ppm=ppm)

def main():
    a=parser(__doc__);a.add_argument('--mzml');a.add_argument('--rt',type=float);a.add_argument('--mz',type=float);a.add_argument('--mode',choices=['DDA','DIA'],default='DDA');x=a.parse_args()
    if x.self_test:
        from glycanextract.core.ms2 import read_ms2,match_feature
        assert callable(read_ms2) and callable(match_feature)
        print('MS2 core import OK');return
    if not x.mzml or x.rt is None or x.mz is None:a.error('--mzml, --rt and --mz required')
    print(match(x.mzml,x.rt,x.mz,x.mode))
if __name__=='__main__':main()
