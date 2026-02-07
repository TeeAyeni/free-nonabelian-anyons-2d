import cmath
import pytest

from python_anyons.bmatrix import B
from python_anyons.fmatrix import F
from python_anyons.rmatrix import R
from python_anyons.fuse import fuse_anyons


def compute_B_from_FR(which, a, b, c, d, e, f):
    # compute B via sum_j F(a,b,c,d,e,j) * R(b,c,j) * conj(F(a,b,c,d,f,j))
    js = fuse_anyons(which, b, c)
    total = 0+0j
    for j in js:
        total += F(which, a, b, c, d, e, j) * R(which, b, c, j) * complex(F(which, a, b, c, d, f, j)).conjugate()
    return total


@pytest.mark.parametrize("which,case", [
    ('Ising', (0, 0.5, 0.5, 0, 0.5, 0.5)),
    ('Ising', (0.5, 0.5, 0.5, 0.5, 0, 0)),
    ('Fibonacci', (1, 1, 1, 1, 0, 0)),
])
def test_b_equals_fr_formula(which, case):
    a, b, c, d, e, f = case
    pyB = B(which, a, b, c, d, e, f)
    frB = compute_B_from_FR(which, a, b, c, d, e, f)
    assert cmath.isclose(pyB, frB, rel_tol=1e-12, abs_tol=1e-12)
