"""
This module contains the thermal equations of state (EOS) implementations.
"""

from typing import TYPE_CHECKING

from .asymptotic_tabulated import AsymptoticDebyeTabulatedPressure
from .debye_anharmonic import DebyeAnharmonicHelmholtz
from .debye_quadratic import DebyeQuadraticThermalPressure
from .debye_tabulated import DebyeTabulatedThermalPressure
from .dewaele import Dewaele2006
from .dorogokupets_oganov import DorogokupetsOganov2007
from .double_debye_helmholtz import (
    DoubleDebyeHelmholtz,
    DoubleDebyeLogMomentHelmholtz,
)
from .holland_powell import (
    HollandPowell2011,
    HollandPowellThermalPressure,
    ThermalModifiedTait,
)
from .linear import (
    LinearThermalPressure,
    LogVolumeThermalPressure,
    SecondOrderTaylorThermalPressure,
    ThermalReferenceStateEOS,
)
from .mie_gruneisen import (
    AsymptoticPowerLawMieGruneisenDebyeExcess,
    MieGruneisenDebye,
    MieGruneisenEinstein,
    Tange2009Debye,
)
from .multi_oscillator import MultiOscillatorGruneisenThermalEOS
from .q_compromise import QCompromiseDebye
from .sound_velocity_debye import SoundVelocityDebyeHelmholtz
from .variable_q import VariableQMieGruneisenDebye

if TYPE_CHECKING:
    from .sokolova2016 import Sokolova2016
else:

    def __getattr__(name: str) -> object:
        # Sokolova2016 is a deprecated alias; resolving it warns.
        if name == "Sokolova2016":
            from .sokolova2016 import _deprecated_alias

            return _deprecated_alias()
        raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


__all__ = [
    "AsymptoticDebyeTabulatedPressure",
    "DoubleDebyeHelmholtz",
    "DoubleDebyeLogMomentHelmholtz",
    "Dewaele2006",
    "DorogokupetsOganov2007",
    "HollandPowell2011",
    "HollandPowellThermalPressure",
    "LinearThermalPressure",
    "QCompromiseDebye",
    "DebyeQuadraticThermalPressure",
    "DebyeTabulatedThermalPressure",
    "DebyeAnharmonicHelmholtz",
    "LogVolumeThermalPressure",
    "MieGruneisenDebye",
    "VariableQMieGruneisenDebye",
    "AsymptoticPowerLawMieGruneisenDebyeExcess",
    "MieGruneisenEinstein",
    "MultiOscillatorGruneisenThermalEOS",
    "Sokolova2016",
    "SecondOrderTaylorThermalPressure",
    "SoundVelocityDebyeHelmholtz",
    "Tange2009Debye",
    "ThermalModifiedTait",
    "ThermalReferenceStateEOS",
]
