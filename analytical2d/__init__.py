"""2D analytical / semi-analytical steady thermal model of H2 adsorption tanks.

Phase 1: uniform source (models A and B with s = 1), finite-difference verification
and comparison with HydrogenAdsorption.jl (Test 13). Submodules are imported explicitly,
e.g. ``from analytical2d import series``.
"""
from .params import Test13, TEST13

__all__ = ["Test13", "TEST13"]
