import cmath
from math import pi, isclose

from python_anyons.bmatrix import B
from python_anyons.fmatrix import F
from python_anyons.rmatrix import R


def test_r_ising_values():
    # Ising R phases
    assert cmath.isclose(R('Ising', 0.5, 0.5, 0), cmath.exp(-1j * pi / 8))
    assert cmath.isclose(R('Ising', 0.5, 0.5, 1), cmath.exp(1j * 3 * pi / 8))


def test_f_ising_values():
    # Ising F-move for four sigma
    val = F('Ising', 0.5, 0.5, 0.5, 0.5, 0, 0)
    assert isclose(val, 1.0 / (2 ** 0.5), rel_tol=1e-12, abs_tol=1e-12)
    val2 = F('Ising', 0.5, 0.5, 0.5, 0.5, 1, 1)
    assert isclose(val2, -1.0 / (2 ** 0.5), rel_tol=1e-12, abs_tol=1e-12)


def test_r_fibonacci_values():
    assert cmath.isclose(R('Fibonacci', 1, 1, 0), cmath.exp(-1j * 4 * pi / 5))
    assert cmath.isclose(R('Fibonacci', 1, 1, 1), cmath.exp(1j * 3 * pi / 5))


def test_f_fibonacci_values():
    p = (1.0 + 5 ** 0.5) / 2.0
    val = F('Fibonacci', 1, 1, 1, 1, 0, 0)
    assert isclose(val, 1.0 / p, rel_tol=1e-12, abs_tol=1e-12)
    val2 = F('Fibonacci', 1, 1, 1, 1, 1, 1)
    assert isclose(val2, -1.0 / p, rel_tol=1e-12, abs_tol=1e-12)


def test_hc_ising_matches_ising():
    # Build hybrid charges: (anyon_charge, abelian_label)
    aa = (0.5, 0)
    bb = (0.5, 0)
    cc = (0.5, 0)
    dd = (0.5, 0)
    ee = (0, 0)
    ff = (0, 0)
    f_hc = F('HCIsing', aa, bb, cc, dd, ee, ff)
    f_plain = F('Ising', 0.5, 0.5, 0.5, 0.5, 0, 0)
    assert isclose(f_hc, f_plain, rel_tol=1e-12, abs_tol=1e-12)
    r_hc = R('HCIsing', aa, bb, (0, 0))
    r_plain = R('Ising', 0.5, 0.5, 0)
    assert cmath.isclose(r_hc, r_plain)


def test_non_splitting_vertices_zero():
    assert F('Ising', 0, 0, 0, 0, 1, 1) == 0
    assert R('Ising', 0.5, 0.5, 0.5) == 0
    assert B('Ising', 0, 0, 0, 0, 1, 1) == 0
    # abelian charges must add up as well
    assert F('HCIsing', (0.5, 0), (0.5, 0), (0.5, 0), (0.5, 0), (0, 5), (0, 0)) == 0
