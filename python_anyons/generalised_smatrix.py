from math import sqrt

from .conjugate_charge import conjugate_charge
from .fmatrix import F
from .particle_set import particle_set
from .qd import qd
from .rmatrix import R
from .total_qd import total_quantum_dimension


def generalised_smatrix(which_anyon, a, b, c):
    particle_types = particle_set(which_anyon)
    if not isinstance(particle_types, list):
        raise ValueError(f'Unsupported torus particle set for {which_anyon}')

    total_dim = total_quantum_dimension(which_anyon)
    a_conj = conjugate_charge(which_anyon, a)

    s_val = 0j
    for e in particle_types:
        s_val += (
            F(which_anyon, a_conj, a, b, b, 0, e)
            * R(which_anyon, a, b, e)
            * R(which_anyon, b, a, e)
            * complex(F(which_anyon, a_conj, a, b, b, c, e)).conjugate()
        )
    return s_val * qd(which_anyon, a) * qd(which_anyon, b) / (sqrt(qd(which_anyon, c)) * total_dim)