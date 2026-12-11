""" This file will contain the calculations needed for the project in which
we investigate the absorption of two-entangled photons by non-interacting atoms,
we will mainly use sympy to start"""

import sympy as sp
from sympy import pretty_print # to print matrices vertically

# In this section we will build the photonic sub-system
# We define the basis states for photons as |E>, |L> and |O> to mean states in which
# the photons arrive early, late or is absorbed respectively and construct the tensor states

early_basis = sp.Matrix([[1, 0, 0]])
late_basis = sp.Matrix([[0, 1, 0]])
absorbed_basis = sp.Matrix([[0, 0, 1]])

# The tensor states are
E_early = sp.kronecker_product(early_basis, early_basis)  # both photons arriving early
L_late = sp.kronecker_product(late_basis, late_basis)  # both photons arriving late
Early_Late = sp.kronecker_product(
    early_basis, late_basis
)  # will be used to construct entangled state
Late_Early = sp.kronecker_product(
    late_basis, early_basis
)  # will be used to construct entangled state
absorbed_late = sp.kronecker_product(
    absorbed_basis, late_basis
)  # early photon absorbed and late photon remains, will be used for Hamiltonian
early_absorbed = sp.kronecker_product(
    early_basis, absorbed_basis
)  # early photon remains, late photon absorbed, will be used in Hamiltonian

absorbed_early = sp.kronecker_product(
    absorbed_basis, early_basis
)  # first photon absorbed second photon which came early remains
late_absorbed = sp.kronecker_product(
    late_basis, absorbed_basis
)  # first photon is "late" second photon which came early gets abosrbed
absorbed_absorbed = sp.kronecker_product(
    absorbed_basis, absorbed_basis
)  # both photons are abosrbed, will be used in Hamiltonian

identity_photonic = (
    sp.transpose(E_early) * E_early
    + sp.transpose(L_late) * L_late
    + sp.transpose(absorbed_absorbed) * absorbed_absorbed
    + sp.transpose(absorbed_late) * absorbed_late
    + sp.transpose(early_absorbed) * early_absorbed
    + sp.transpose(absorbed_early) * absorbed_early
    + sp.transpose(late_absorbed) * late_absorbed
    + sp.transpose(Early_Late) * Early_Late
    + sp.transpose(Late_Early) * Late_Early
)  # Here we build the identity matrix of the photonic subsystem just
# to check that we properly build the system
pretty_print(identity_photonic)

# Now we will define the entangled photon ansatz
PHI = (1 / sp.sqrt(2)) * (Early_Late + Late_Early)  # entangled photonic wavefunction

# ----------------------------------------------------------------------------------
# We will now build the atomic subsystem. We are interested in a two level system for
# two non-interacting atoms
# We first define the atomic basis for |g> and |e> that define ground and excited state
ground = sp.Matrix([[1, 0]])
excited = sp.Matrix([[0, 1]])
g_ground = sp.kronecker_product(ground, ground)  # both atoms in the ground state
e_excited = sp.kronecker_product(excited, excited)  # both atoms in the excited state
ground_excited = sp.kronecker_product(
    ground, excited
)  # one atom in the ground state the other in the excited state
excited_ground = sp.kronecker_product(
    excited, ground
)  # one atom in the ground state the other in the excited state

identity_atomic = (
    sp.transpose(g_ground) * g_ground
    + sp.transpose(e_excited) * e_excited
    + sp.transpose(ground_excited) * ground_excited
    + sp.transpose(excited_ground) * excited_ground
)  # Here we build the identity matrix of the atomic subsystem just to check that
# we properly build the system
pretty_print(identity_atomic)
