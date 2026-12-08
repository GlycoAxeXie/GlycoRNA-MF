"""mzML-only input validation; spectra are read directly without conversion."""
from contextlib import contextmanager
from pathlib import Path
import xml.etree.ElementTree as ET


def validate_mzml_path(path):
    """Reject unsupported extensions and non-mzML content before processing."""
    path=Path(path).expanduser().resolve()
    if path.suffix.lower()!='.mzml':
        raise ValueError('Only .mzML mass-spectrometry input is supported. 仅支持 .mzML 格式的质谱文件。')
    if not path.is_file():raise FileNotFoundError(str(path))
    try:
        with path.open('rb') as stream:
            root=next(ET.iterparse(stream,events=('start',)))[1]
            kind=root.tag.rsplit('}',1)[-1]
    except (ET.ParseError,StopIteration) as exc:
        raise ValueError('Invalid mzML XML file. 文件不是有效的 mzML XML。') from exc
    if kind not in ('mzML','indexedmzML'):
        raise ValueError('The XML root is not mzML or indexedmzML. 文件内容不是 mzML 格式。')
    return path


@contextmanager
def prepared_ms1_input(path,include_ms2=False):
    """Yield the original validated mzML; preserve all source spectra unchanged.

    include_ms2 remains API-compatible with existing callers. No conversion,
    peak picking, scan filtering, or temporary mzML generation occurs here.
    """
    yield validate_mzml_path(path)
