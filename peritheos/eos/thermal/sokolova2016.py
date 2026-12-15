"""Compatibility imports for the former paper-named thermal EOS module.

``Sokolova2016`` is a deprecated alias of
:class:`MultiOscillatorGruneisenThermalEOS`. Reading an ``.eosmat`` file whose
thermal ``type`` is ``"Sokolova2016"`` is unaffected and does not warn.
"""

from __future__ import annotations

import warnings
from typing import TYPE_CHECKING

from .multi_oscillator import (
    I_gamV,
    MultiOscillatorGruneisenThermalEOS,
    f_gamV,
)

_DEPRECATED_ALIAS = "Sokolova2016"


def _deprecated_alias() -> type[MultiOscillatorGruneisenThermalEOS]:
    """Warn about the alias and return the class it names."""
    warnings.warn(
        "Sokolova2016 is deprecated; use MultiOscillatorGruneisenThermalEOS, "
        "the same class. Reading .eosmat files with thermal type "
        '"Sokolova2016" is unaffected.',
        DeprecationWarning,
        # The caller of the module __getattr__ that called this function.
        stacklevel=3,
    )
    return MultiOscillatorGruneisenThermalEOS


if TYPE_CHECKING:
    Sokolova2016 = MultiOscillatorGruneisenThermalEOS
else:

    def __getattr__(name: str) -> object:
        if name == _DEPRECATED_ALIAS:
            return _deprecated_alias()
        raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


__all__ = [
    "I_gamV",
    "MultiOscillatorGruneisenThermalEOS",
    "Sokolova2016",
    "f_gamV",
]
