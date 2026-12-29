"""line_of_sight.py - share of the pore volume from which a straight path of length 2 L along the flow meets no wall (section S8 of the supplementary material).

  python line_of_sight.py P 0.65 15         angle to the cell axis in the x-z plane in degrees, or 111 for the body diagonal
Needs numpy and scipy. The table model/line_of_sight.csv was made with this function."""
import sys

import numpy as np
from scipy.stats import qmc

import tpms_geom as tg


def share(family, porosity, angle, length=2.0, step=0.01):
    a = np.radians(angle)
    n = np.ones(3) / 3 ** 0.5 if angle == 111 else np.array([np.cos(a), 0, np.sin(a)])
    c = tg.continuous_threshold(family, porosity, 128)
    x = 2 * np.pi * qmc.Sobol(3, seed=1).random(2 ** 15)
    x = x[tg.F(family, *x.T) < c][:10000]
    m = len(x)
    for _ in range(round(length / step)):
        x = x + 2 * np.pi * step * n
        x = x[tg.F(family, *x.T) < c]
    return len(x) / m


if __name__ == "__main__":
    print(share(sys.argv[1], float(sys.argv[2]), float(sys.argv[3])))
