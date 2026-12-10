"""Single-cell preprocessing with optional Hi-C support."""
import sys as _sys

from . import precellar as _native
from .precellar import *
from .precellar import __version__

for _name in ("aligners", "sinks", "utils", "examples", "middleware"):
    _sys.modules[f"{__name__}.{_name}"] = getattr(_native, _name)
