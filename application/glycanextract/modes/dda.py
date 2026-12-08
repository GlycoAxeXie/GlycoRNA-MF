from .base import AnalysisMode
from glycanextract.core.pipeline import analyze
class DDAMode(AnalysisMode):
    """DDA module. Identification and scoring intentionally use MS1 only."""
    name='DDA'
    def analyze(self, mzml_path, library_path):
        return analyze(mzml_path, library_path, score_threshold=80)
