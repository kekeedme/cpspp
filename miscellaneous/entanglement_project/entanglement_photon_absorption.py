""" This file will contain the calculations needed for the project in which
we investigate the absorption of two-entangled photons by non-interacting atoms"""

import sympy as sp
import numpy as np

# In this section we will build the photonic sub-system
# We define the basis states for photons as |E>, |L> and |O> to mean states in which
# the photons arrive early, late or is absorbed respectively and construct the tensor states

early_basis = np.array([1, 0, 0]).transpose()
late_basis = np.array([0, 1, 0]).transpose()
absorbed_basis = np.array([0, 0, 1]).transpose()

# The tensor states are
E_early = np.kron(early_basis, early_basis)  # both photons arriving early
L_late = np.kron(late_basis, late_basis)  # both photons arriving late
Early_Late = np.kron(
    early_basis, late_basis
)  # will be used to construct entangled state
Late_Early = np.kron(
    late_basis, early_basis
)  # will be used to construct entangled state
absorbed_late = np.kron(
    absorbed_basis, late_basis
)  # early photon absorbed and late photon remains, will be used for Hamiltonian
early_absorbed = np.kron(
    early_basis, absorbed_basis
)  # early photon remains, late photon absorbed, will be used in Hamiltonian
absorbed_absorbed = np.kron(
    absorbed_basis, absorbed_basis
)  # both photons are abosrbed, will be used in Hamiltonian

#identity_photonic = np.outer(E_early,E_early) + np.outer(L_late,L_late) + np.outer(E_early,L_late) + np.outer(Early_Late,Early_Late) + np.outer(L_late,E_early) + np.outer(E_early,Early_Late)
#print (identity_photonic)