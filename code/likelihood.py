# ============================================================
# likelihood.py
# Full redshift data (no cut). 
# ============================================================
import numpy as np
from numpy.linalg import inv

c = 2.99792458e5   # speed of light [km/s]

# ------------------------------------------------------------
# Dimensionless Cosmography functions (single source of truth)
# ------------------------------------------------------------
def E(z, q0, j0, s0):
    """E(z) = H(z) / H0."""
    y = z / (1 + z)
    return (1 + (1 + q0) * y
            + (1 + q0 + j0/2. - q0**2/2.) * y**2
            + (6 + 3*j0 + 6*q0 - 4*q0*j0
               - 3*q0**2 + 3*q0**3 - s0) * y**3 / 6.)

def DL(z, q0, j0, s0):
    """DL(z) = d_L(z) * H0 / c."""
    y = z / (1 + z)
    return (y
            + (3 - q0) * y**2 / 2.
            + (11 - j0 - 5*q0 + 3*q0**2) * y**3 / 6.
            + (50 - 7*j0 - 26*q0 + 10*q0*j0
               + 21*q0**2 - 15*q0**3 + s0) * y**4 / 24.)

def H(z, H0, q0, j0, s0):
    """H(z) [km/s/Mpc]."""
    return H0 * E(z, q0, j0, s0)

def dL(z, H0, q0, j0, s0):
    """d_L(z) [Mpc]."""
    return (c / H0) * DL(z, q0, j0, s0)

# ============================================================
# SNIa: Pantheon+
# ============================================================
_data = np.genfromtxt('../data/Pantheon+.dat', delimiter=None, names=True,
                      dtype=None, encoding='ascii')
zsn   = _data['zHD']
m_obs = _data['m_b_corr']

with open('../data/Pantheon+_STAT+SYS.cov', 'r') as _f:
    _dim = int(_f.readline().strip())
_cov_flat = np.loadtxt('../data/Pantheon+_STAT+SYS.cov', skiprows=1)
_covsn    = _cov_flat.reshape(_dim, _dim)
_invcov   = np.linalg.pinv(_covsn)

def snlike(H0, q0, j0, s0):
    dl     = dL(zsn, H0, q0, j0, s0)
    th_mag = 5.0 * np.log10(dl)
    delta  = m_obs - th_mag

    Acov = np.dot(delta, _invcov)
    magA = np.dot(Acov, delta)
    magB = np.sum(Acov)
    magC = np.sum(_invcov)
    chi2 = magA - magB**2 / magC
    return -0.5 * chi2

# ============================================================
# OHD / cosmic chronometers
# ============================================================
_data = np.genfromtxt('../data/HzTable_MM_BC32.txt')
zcc   = _data[:, 0]
Hcc   = _data[:, 1]
sigcc = _data[:, 2]

_zmod, _imf, _slib, _sps, _spsooo = np.genfromtxt(
    '../data/data_MM20.dat', comments='#',
    usecols=(0, 1, 2, 3, 4), unpack=True)

_cov_mat = np.diag(sigcc**2)
for _tmpl in (_imf, _spsooo):
    _f = np.interp(zcc, _zmod, _tmpl) / 100.0
    _cov_mat += np.outer(Hcc * _f, Hcc * _f)
_inv_cov = inv(_cov_mat)

def cclike(H0, q0, j0, s0):
    delta = H(zcc, H0, q0, j0, s0) - Hcc
    chi2  = delta @ _inv_cov @ delta
    return -0.5 * chi2

# ============================================================
# DESI DR2 BAO (Parameter: M = H0 * rd = beta * 1e4)
# ============================================================
_raw = np.loadtxt('../data/desi_gaussian_bao_ALL_GCcomb_mean.txt', dtype=str)
z_bao    = _raw[:, 0].astype(float)
obs_bao  = _raw[:, 1].astype(float)
quantity = _raw[:, 2].tolist()

_C_bao     = np.loadtxt('../data/desi_gaussian_bao_ALL_GCcomb_cov.txt')
_C_bao_inv = inv(_C_bao)

def bao_theory(beta, q0, j0, s0):
    M    = beta * 1.0e4
    pref = c / M
    th   = np.empty_like(obs_bao)
    for i, (z, q) in enumerate(zip(z_bao, quantity)):
        Ez = E(z, q0, j0, s0)
        DM = DL(z, q0, j0, s0) / (1.0 + z)
        if q == 'DV_over_rs':
            th[i] = pref * (z * DM**2 / Ez) ** (1.0/3.0)
        elif q == 'DM_over_rs':
            th[i] = pref * DM
        elif q == 'DH_over_rs':
            th[i] = pref / Ez
        else:
            raise ValueError(f"Unknown BAO quantity: {q}")
    return th

def baolike(beta, q0, j0, s0):
    delta = bao_theory(beta, q0, j0, s0) - obs_bao
    chi2  = delta @ _C_bao_inv @ delta
    return -0.5 * chi2