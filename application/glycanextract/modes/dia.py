from .base import AnalysisMode
class DIAMode(AnalysisMode):
    """Reserved independent DIA processing module; shares core MS1 components."""
    name='DIA'
    def analyze(self, mzml_path, library_path):
        raise NotImplementedError('DIA module reserved for the next validation stage.')
