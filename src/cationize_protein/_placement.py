"""Reproducible hydrogen and missing-atom placement.

OpenMM starts new hydrogens from ``random.random()`` offsets and relaxes them on
the default platform, so identical inputs gave coordinates differing by Å-scale
amounts from run to run. A fixed seed plus the Reference platform removes both
sources without touching any force field or later minimization.
"""
from contextlib import contextmanager
import random


@contextmanager
def reproducible_placement(seed=0):
    """Yield the Reference platform with a fixed seed; restore the caller's generator."""
    from openmm import Platform
    state = random.getstate()
    random.seed(seed)
    try:
        yield Platform.getPlatformByName('Reference')
    finally:
        random.setstate(state)
