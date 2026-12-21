"""Central path definitions. Every script imports these; set CPI_ROOT to relocate the repository."""

import os

ROOT = os.environ.get('CPI_ROOT') or os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(ROOT, 'data')  # filled from the Zenodo record (see data/README.md)
RAW = os.path.join(DATA, 'raw')  # third-party inputs (replication packages, observations, cyclones)
DERIVED = os.path.join(DATA, 'derived')  # placebo climates and other derived series
PICTRL = os.path.join(DERIVED, 'cmip6_picontrol')  # control-run El Nino indices and global/country temperatures
RESULTS = os.path.join(ROOT, 'results')  # analysis outputs (JSON); recreated by the pipeline
FIG = os.path.join(ROOT, 'figures', 'output')  # figure files
LIB = os.path.join(ROOT, 'lib')  # shared modules (study ports, meboot)
PIPE = os.path.join(ROOT, 'pipeline')
import sys

if LIB not in sys.path:
    sys.path.insert(0, LIB)
for _d in (RESULTS, FIG, PICTRL):
    os.makedirs(_d, exist_ok=True)
# Global-temperature windows before the shock filter of Bilal & Kanzig. Default: only the mean is removed, so that placebo and observed series are both
# filtered with their trend, as in the study. GMST_DETREND=1 removes a linear trend first (the first version of the analysis, reported as a sensitivity check).
GMST_DETREND = os.environ.get('GMST_DETREND', '0') == '1'


def gmst_window(x):
    import numpy as np

    x = np.asarray(x, float)
    t = np.arange(len(x))
    return x - np.polyval(np.polyfit(t, x, 1), t) if GMST_DETREND else x - x.mean()
