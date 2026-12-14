"""Load aligned spectra exported from the MATLAB pipeline (Xal matrix + ppm axis)."""
import numpy as np
import scipy.io as sio
from config import DATA

def load(run):
    """run = 'R2' (batch 1) or 'R3' (batch 2). Returns (X spectra x points, ppm axis)."""
    X = sio.loadmat(DATA / "spectra" / f"xal_{run}.mat")["Xal"]
    p = np.ravel(sio.loadmat(DATA / "spectra" / f"ppm_{run}.mat")["ppm"])
    return X, p
