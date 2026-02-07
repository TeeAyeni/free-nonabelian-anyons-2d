import subprocess
import numpy as np
import pytest

from python_anyons.hc_anyons_ed_2d_obc import run_hc_anyons_ed_2d_obc


def _octave_available():
    try:
        proc = subprocess.run(['octave', '--version'], stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        return proc.returncode == 0
    except FileNotFoundError:
        return False


def _octave_eigenvalues(which, N=2, Lx=2, Ly=2):
    cmd_eval = (
        f"addpath(pwd); format long g; global WhichAnyon Lx Ly N tx ty; WhichAnyon='{which}'; N={N}; Lx={Lx}; Ly={Ly}; tx=1; ty=1; HCAnyonsED2DLatticeOBC; exit"
    )
    proc = subprocess.run(['octave', '--eval', cmd_eval], stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    out = proc.stdout + '\n' + proc.stderr
    # parse E = block or numbers after 'E ='
    import re
    m = re.search(r"E\s*=([\s\S]*)$", out)
    if not m:
        nums = re.findall(r"[-+]?[0-9]*\.?[0-9]+(?:[eE][-+]?[0-9]+)?", out)
    else:
        block = m.group(1)
        nums = re.findall(r"[-+]?[0-9]*\.?[0-9]+(?:[eE][-+]?[0-9]+)?", block)
    vals = [float(x) for x in nums]
    return np.array(sorted(vals))


@pytest.mark.skipif(not _octave_available(), reason='Octave not available')
@pytest.mark.parametrize('which', ['Ising', 'Fibonacci'])
def test_ed_driver_matches_octave(which):
    N = 2; Lx = 2; Ly = 2
    e_oct = _octave_eigenvalues(which, N=N, Lx=Lx, Ly=Ly)
    e_py = run_hc_anyons_ed_2d_obc(which, N=N, Lx=Lx, Ly=Ly)
    assert e_oct.shape == e_py.shape
    diff = np.abs(np.sort(e_oct) - np.sort(e_py.real))
    assert np.all(diff < 1e-6), f'max diff {diff.max()}'
