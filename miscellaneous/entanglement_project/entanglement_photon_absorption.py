""" This file will contain the calculations needed for the project in which
we investigate the absorption of two-entangled photons by non-interacting atoms"""

import sympy as sp
import numpy as np

# In this section we will build the photonic sub-system
# We define the basis states for photons as |E>, |L> and |O> to mean states in which
# the photons arrive early, late or is absorbed respectively and construct the tensor states

early_basis = np.array([1, 0, 0])
late_basis = np.array([0, 1, 0])
absorbed_basis = np.array([0, 0, 0])

# The tensor states are
E_early = np.tensordot(early_basis, early_basis, 0)  # both photons arriving early
L_late = np.tensordot(late_basis, late_basis, 0)  # both photons arriving late
Early_Late = np.tensordot(
    early_basis, late_basis, 0
)  # will be used to construct entangled state
Late_Early = np.tensordot(
    late_basis, early_basis, 0
)  # will be used to construct entangled state
absorbed_late = np.tensordot(
    absorbed_basis, late_basis, 0
)  # early photon absorbed and late photon remains, will be used for Hamiltonian
early_absorbed = np.tensordot(
    early_basis, absorbed_basis, 0
)  # early photon remains, late photon absorbed, will be used in Hamiltonian
absorbed_absorbed = np.tensordot(
    absorbed_basis, absorbed_basis, 0
)  # both photons are abosrbed, will be used in Hamiltonian
identity_photonic = E_early + L_late + Early_Late + Late_Early + absorbed_late + early_absorbed + absorbed_absorbed

print(identity_photonic)