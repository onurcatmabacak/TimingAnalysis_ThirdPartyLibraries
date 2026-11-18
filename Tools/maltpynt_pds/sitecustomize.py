"""Compatibility shim for MaLTPyNT 2.0.1 on Python 3.11."""
import collections
import collections.abc

for _name in dir(collections.abc):
    if not _name.startswith("_") and not hasattr(collections, _name):
        setattr(collections, _name, getattr(collections.abc, _name))

import numpy as _np
for _name, _value in {"float": float, "int": int, "bool": bool, "complex": complex,
                     "object": object, "str": str, "long": int, "unicode": str}.items():
    if not hasattr(_np, _name):
        setattr(_np, _name, _value)
