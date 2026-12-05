"""Locate the real PlotUtils Python package without importing ROOT."""
import importlib.util
from pathlib import Path
import sys


def locate_plotutils(explicit=None, fallback_roots=()):
    if explicit:
        candidates = [Path(explicit), Path(explicit)/'PlotUtils']
    else:
        candidates = []
        try:
            spec = importlib.util.find_spec('PlotUtils')
        except (ImportError, ValueError):
            spec = None
        if spec and spec.submodule_search_locations:
            candidates.extend(Path(x) for x in spec.submodule_search_locations)
        for entry in list(sys.path)+list(fallback_roots):
            if entry:
                p = Path(entry)
                candidates.extend([p/'PlotUtils', p])
    checked = []
    for p in candidates:
        p = p.resolve()
        if p in checked: continue
        checked.append(p)
        if (p/'__init__.py').is_file() and (p/'LoadPlotUtilsLib.py').is_file():
            return p
    raise FileNotFoundError(
        'Cannot find a complete PlotUtils Python package. In your configured '
        'GPVM shell locate PlotUtils.LoadPlotUtilsLib.__file__, then supply '
        '--plotutils-python-dir with its containing PlotUtils directory. '
        'The package is required in addition to the compiled opt libraries.')
