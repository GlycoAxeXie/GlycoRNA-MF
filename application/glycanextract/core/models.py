from dataclasses import dataclass, field
from typing import Optional

@dataclass
class GlycanFeature:
    code: str
    library_name: str
    description: str
    rt: float
    charge: int
    theoretical_mz: float
    observed_mz: float
    ppm: float
    height: float
    score: float
    area: float = 0.0
    color: str = '#00AEEF'
    visible: bool = True
    xic_rt: list[float] = field(default_factory=list)
    xic_raw: list[float] = field(default_factory=list)
    xic_smooth: list[float] = field(default_factory=list)
