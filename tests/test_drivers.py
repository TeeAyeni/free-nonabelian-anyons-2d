"""Physics checks of the Python drivers that do not need MATLAB/Octave."""
import itertools

import numpy as np
import pytest

from python_anyons import (
    build_hamiltonian_2d_obc,
    build_hamiltonian_on_torus,
    run_hc_anyons_ed_2d_obc,
    run_hc_anyons_ed_on_torus,
)


def tight_binding_obc(Lx, Ly, tx, ty):
    kx = np.pi * np.arange(1, Lx + 1) / (Lx + 1)
    ky = np.pi * np.arange(1, Ly + 1) / (Ly + 1)
    return np.sort((-2 * tx * np.cos(kx)[:, None] - 2 * ty * np.cos(ky)[None, :]).ravel())


def test_single_particle_obc_spectrum():
    # one hard-core boson on an open Lx x Ly lattice: separable tight-binding spectrum
    Lx, Ly, tx, ty = 3, 4, 0.7, 1.3
    E = run_hc_anyons_ed_2d_obc('HCB', N=1, Lx=Lx, Ly=Ly, tx=tx, ty=ty)
    np.testing.assert_allclose(E.real, tight_binding_obc(Lx, Ly, tx, ty), atol=1e-12)


@pytest.mark.parametrize('N', [2, 3, 4])
def test_free_fermion_obc_spectrum(N):
    # N free fermions: every sum of N distinct single-particle energies (Slater determinants)
    Lx, Ly, tx, ty = 3, 3, 0.7, 1.3
    E = run_hc_anyons_ed_2d_obc('Fermion', N=N, Lx=Lx, Ly=Ly, tx=tx, ty=ty)
    eps = tight_binding_obc(Lx, Ly, tx, ty)
    exact = np.sort([sum(occupied) for occupied in itertools.combinations(eps, N)])
    np.testing.assert_allclose(E.real, exact, atol=1e-12)


@pytest.mark.parametrize('Ly', [3, 4, 5])
def test_single_fibonacci_anyon_on_ring_sees_twist(Ly):
    # on a 1 x Ly torus, crossing the boundary gives the phase (R^{tau tau}_tau)^2 = exp(6 pi i / 5)
    E = run_hc_anyons_ed_on_torus('Fibonacci', N=1, Lx=1, Ly=Ly, tx=0.0, ty=1.0)
    theta = 6 * np.pi / 5
    exact = np.sort(-2 * np.cos((2 * np.pi * np.arange(Ly) + theta) / Ly))
    np.testing.assert_allclose(E.real, exact, atol=1e-12)


@pytest.mark.parametrize('build', [build_hamiltonian_2d_obc, build_hamiltonian_on_torus])
@pytest.mark.parametrize('model', ['Fibonacci', 'Ising'])
def test_hamiltonian_is_hermitian(build, model):
    H = build(model, N=2, Lx=3, Ly=2, tx=0.7, ty=1.3).toarray()
    assert H.any()
    np.testing.assert_allclose(H, H.conj().T, rtol=0, atol=1e-12)


@pytest.mark.parametrize('model', ['HCB', 'Fermion'])
def test_torus_rejects_models_unsupported_by_matlab(model):
    with pytest.raises(ValueError):
        build_hamiltonian_on_torus(model, N=2, Lx=2, Ly=2)
