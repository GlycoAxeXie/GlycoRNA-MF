"""MS1-only GlycanExtract scoring. No MS2 evidence is used."""
from dataclasses import dataclass

@dataclass(frozen=True)
class ScoreWeights:
    mass: float = 25.0
    isotope_spacing: float = 20.0
    isotope_pattern: float = 25.0
    chromatogram: float = 20.0
    signal: float = 10.0

HIGH_CONFIDENCE = 80.0
MEDIUM_CONFIDENCE = 65.0

def confidence(score: float) -> str:
    if score >= HIGH_CONFIDENCE: return 'High'
    if score >= MEDIUM_CONFIDENCE: return 'Medium'
    return 'Low'
