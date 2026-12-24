# ============================================================
# likelihood_cut.py
# Low-redshift data (z <= 1.0)
# ============================================================
import numpy as np
from numpy.linalg import inv

c = 2.99792458e5
Z_CUT = 0.5  # set redshift cut

def E(z, q0, j0, s0):
    y = z / (1 + z)
    return (1 + (1 + q0) * y + (1 + q0 + j0/2. - q0**2/2.) * y**2
            + (6 + 3*j0 + 6*q0 - 4*q0*j0 - 3*q0**2 + 3*q0**3 - s0) * y**3 / 6.)

def DL(z, q0, j0, s0):
    y = z / (1 + z)
    return (y + (3 - q0) * y**2 / 2. + (11 - j0 - 5*q0 + 3*q0**2) * y**3 / 6.
            + (50 - 7*j0 - 26*q0 + 10*q0*j0 + 21*q0**2 - 15*q0**3 + s0) * y**4 / 24.)

def H(z, H0, q0, j0, s0): return H0 * E(z, q0, j0, s0)
def dL(z, H0, q0, j0, s0): return (c / H0) * DL(z, q0, j0, s0)

# ============================================================
# SNIa (Cut)
# ============================================================
_data = np.genfromtxt('../data/Pantheon+.dat', delimiter=None, names=True, dtype=None, encoding='ascii')
_mask_sn = _data['zHD'] <= Z_CUT
zsn   = _data['zHD'][_mask_sn]
m_obs = _data['m_b_corr'][_mask_sn]

with open('../data/Pantheon+_STAT+SYS.cov', 'r') as _f: _dim = int(_f.readline().strip())
_cov_flat = np.loadtxt('../data/Pantheon+_STAT+SYS.cov', skiprows=1)
_covsn    = _cov_flat.reshape(_dim, _dim)[np.ix_(_mask_sn, _mask_sn)] 
_invcov   = np.linalg.pinv(_covsn)

def snlike(H0, q0, j0, s0):
    dl = dL(zsn, H0, q0, j0, s0)
    delta = m_obs - 5.0 * np.log10(dl)
    Acov = np.dot(delta, _invcov)
    magA = np.dot(Acov, delta); magB = np.sum(Acov); magC = np.sum(_invcov)
    return -0.5 * (magA - magB**2 / magC)

# ============================================================
# OHD (Cut)
# ============================================================
_data = np.genfromtxt('../data/HzTable_MM_BC32.txt')
_mask_cc = _data[:, 0] <= Z_CUT
zcc   = _data[_mask_cc, 0]
Hcc   = _data[_mask_cc, 1]
sigcc = _data[_mask_cc, 2]

_zmod, _imf, _slib, _sps, _spsooo = np.genfromtxt('../data/data_MM20.dat', comments='#', usecols=(0, 1, 2, 3, 4), unpack=True)
_cov_mat = np.diag(sigcc**2)
for _tmpl in (_imf, _spsooo):
    _f = np.interp(zcc, _zmod, _tmpl) / 100.0
    _cov_mat += np.outer(Hcc * _f, Hcc * _f)
_inv_cov = inv(_cov_mat)

def cclike(H0, q0, j0, s0):
    delta = H(zcc, H0, q0, j0, s0) - Hcc
    return -0.5 * (delta @ _inv_cov @ delta)

# ============================================================
# DESI BAO (Cut)
# ============================================================
_raw = np.loadtxt('../data/desi_gaussian_bao_ALL_GCcomb_mean.txt', dtype=str)
_z_all    = _raw[:, 0].astype(float)
_obs_all  = _raw[:, 1].astype(float)
_quant_all= _raw[:, 2].tolist()
_C_bao_all= np.loadtxt('../data/desi_gaussian_bao_ALL_GCcomb_cov.txt')

_mask_bao = _z_all <= Z_CUT
z_bao    = _z_all[_mask_bao]
obs_bao  = _obs_all[_mask_bao]
quantity = [q for q, m in zip(_quant_all, _mask_bao) if m]
_C_bao   = _C_bao_all[np.ix_(_mask_bao, _mask_bao)] 
_C_bao_inv = inv(_C_bao)

def bao_theory(beta, q0, j0, s0):
    M = beta * 1.0e4; pref = c / M
    th = np.empty_like(obs_bao)
    for i, (z, q) in enumerate(zip(z_bao, quantity)):
        Ez = E(z, q0, j0, s0); DM = DL(z, q0, j0, s0) / (1.0 + z)
        if q == 'DV_over_rs': th[i] = pref * (z * DM**2 / Ez) ** (1.0/3.0)
        elif q == 'DM_over_rs': th[i] = pref * DM
        elif q == 'DH_over_rs': th[i] = pref / Ez
    return th

def baolike(beta, q0, j0, s0):
    delta = bao_theory(beta, q0, j0, s0) - obs_bao
    return -0.5 * (delta @ _C_bao_inv @ delta)
