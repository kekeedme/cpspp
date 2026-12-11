""" This file will contain the calculations needed for the project in which
we investigate the absorption of two-entangled photons by non-interacting atoms"""

#import sympy as sp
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

absorbed_early = np.kron(
    absorbed_basis, early_basis
)  # first photon absorbed second photon which came early remains
late_absorbed = np.kron(
    late_basis, absorbed_basis
)  # first photon is "late" second photon which came early gets abosrbed
absorbed_absorbed = np.kron(
    absorbed_basis, absorbed_basis
)  # both photons are abosrbed, will be used in Hamiltonian

identity_photonic = (
    np.outer(E_early, E_early)
    + np.outer(L_late, L_late)
    + np.outer(absorbed_absorbed, absorbed_absorbed)
    + np.outer(absorbed_late, absorbed_late)
    + np.outer(early_absorbed, early_absorbed)
    + np.outer(absorbed_early, absorbed_early)
    + np.outer(late_absorbed, late_absorbed)
    + np.outer(Early_Late, Early_Late)
    + np.outer(Late_Early, Late_Early)
)  # Here we build the identity matrix of the photonic subsystem just to check that we properly build the system
print(identity_photonic)

# Now we will define the entangled photon ansatz
PHI = (1 / np.sqrt(2)) * (Early_Late + Late_Early)  # entangled photonic wavefunction
# ----------------------------------------------------------------------------------
# We will now build the atomic subsystem. We are interested in a two level system for two non-interacting atoms
# We first define the atomic basis for |g> and |e> that define ground and excited state
ground = np.array([1, 0]).transpose()
excited = np.array([0, 1]).transpose()
g_ground = np.kron(ground, ground)  # both atoms in the ground state
e_excited = np.kron(excited, excited)  # both atoms in the excited state
ground_excited = np.kron(
    ground, excited
)  # one atom in the ground state the other in the excited state
excited_ground = np.kron(
    excited, ground
)  # one atom in the ground state the other in the excited state

identity_atomic = (
    np.outer(g_ground, g_ground)
    + np.outer(e_excited, e_excited)
    + np.outer(ground_excited, ground_excited)
    + np.outer(excited_ground, excited_ground)
)  # Here we build the identity matrix of the atomic subsystem just to check that we properly build the system
print(identity_atomic)
