from abc import ABC, abstractmethod
class AnalysisMode(ABC):
    name = 'BASE'
    @abstractmethod
    def analyze(self, mzml_path, library_path): ...
