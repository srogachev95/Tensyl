"""Fixed integration rule for smooth, bounded reference meridians."""

import numpy as np

POINTS, WEIGHTS = np.polynomial.legendre.leggauss(48)
