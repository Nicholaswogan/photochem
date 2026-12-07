"""Detached parameters for Photochem's supported reaction rate laws."""

from dataclasses import dataclass
from enum import IntEnum
from types import MappingProxyType
from typing import Mapping, Optional


class FalloffType(IntEnum):
    """Falloff formulas supported by Photochem."""

    NoFalloff = 0
    TroeWithoutT2Falloff = 1
    TroeWithT2Falloff = 2
    JPLFalloff = 3


NoFalloff = FalloffType.NoFalloff


@dataclass(frozen=True)
class ElementaryRate:
    """Arrhenius parameters for A * T**b * exp(-Ea/T)."""

    A: float
    b: float
    Ea: float


@dataclass(frozen=True)
class ThreeBodyRate:
    """Arrhenius parameters and collider efficiencies for a three-body rate."""

    A: float
    b: float
    Ea: float
    default_efficiency: Optional[float] = None
    efficiencies: Optional[Mapping[str, float]] = None

    def __post_init__(self):
        if self.efficiencies is not None:
            object.__setattr__(self, "efficiencies", MappingProxyType(dict(self.efficiencies)))


@dataclass(frozen=True)
class FalloffRate:
    """Parameters for the existing low/high-pressure rate and falloff formula."""

    falloff_type: FalloffType
    A0: float
    b0: float
    Ea0: float
    Ainf: float
    binf: float
    Eainf: float
    A_T: Optional[float] = None
    T1: Optional[float] = None
    T2: Optional[float] = None
    T3: Optional[float] = None
    default_efficiency: Optional[float] = None
    efficiencies: Optional[Mapping[str, float]] = None

    def __post_init__(self):
        if self.efficiencies is not None:
            object.__setattr__(self, "efficiencies", MappingProxyType(dict(self.efficiencies)))
