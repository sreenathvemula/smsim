"""Constants of smsim.fi, rounded to REAL (float32) as the Fortran stores them."""

import numpy as np

# smsim.fi sets pi, twopi, pidiv2 to these literals on every include.
PI = float(np.float32(3.1415926536))
TWOPI = float(np.float32(6.2831853072))
PIDIV2 = float(np.float32(1.5707963263))
