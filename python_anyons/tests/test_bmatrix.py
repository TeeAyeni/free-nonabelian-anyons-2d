import subprocess
import cmath
import pytest

from python_anyons.bmatrix import B
from python_anyons.fmatrix import F
from python_anyons.rmatrix import R
from python_anyons.fuse import fuse_anyons


def _octave_B(which, a, b, c, d, e, f):
    # Call Octave to compute B and return as complex
    # Use printf to output real and imag parts accurately
    def _fmt(x):
        # format hybrid charges (tuples) as Octave row vectors [x y]
        if isinstance(x, tuple) or isinstance(x, list):
            return '[' + ' '.join(str(xx) for xx in x) + ']'
        return str(x)

    cmd = (
        f"addpath(pwd); global WhichAnyon; WhichAnyon='{which}'; v = B({_fmt(a)},{_fmt(b)},{_fmt(c)},{_fmt(d)},{_fmt(e)},{_fmt(f)}); "
        "printf('%.17g %.17g\\n', real(v), imag(v)); exit"
    )
    proc = subprocess.run(['octave', '--eval', cmd], stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    out = proc.stdout.strip()
    if not out:
        pytest.skip('Octave did not return value for B')
    re_str, im_str = out.split()
    return complex(float(re_str), float(im_str))


@pytest.mark.parametrize("case", [
    (0, 0.5, 0.5, 0, 0.5, 0.5),
    (0.5, 0.5, 0.5, 0.5, 0, 0),
    (0.5, 0.5, 1, 0, 1, 1),
])
def test_bmatrix_ising_matches_octave(case):
    a, b, c, d, e, f = case
    py = B('Ising', a, b, c, d, e, f)
    octv = _octave_B('Ising', a, b, c, d, e, f)
    assert cmath.isclose(py, octv, rel_tol=1e-12, abs_tol=1e-12)


@pytest.mark.parametrize("which, case", [
    ('HCFib', ( (1,0), (1,0), (1,0), (1,0), (0,0), (0,0) )),
    ('HCFermion', ( (1,0), (1,0), (1,0), (1,0), (0,0), (0,0) )),
])
def test_bmatrix_hybrid_matches_octave(which, case):
    # hybrid cases: charges as tuples (anyon, abelian)
    a, b, c, d, e, f = case
    py = B(which, a, b, c, d, e, f)
    octv = _octave_B(which, a, b, c, d, e, f)
    assert cmath.isclose(py, octv, rel_tol=1e-12, abs_tol=1e-12)


def test_non_splitting_vertices_zero():
    # pick charges that don't fuse to the target
    assert F('Ising', 0, 0, 0, 0, 1, 1) == 0
    assert R('Ising', 0.5, 0.5, 0.5) == 0
    assert B('Ising', 0, 0, 0, 0, 1, 1) == 0
