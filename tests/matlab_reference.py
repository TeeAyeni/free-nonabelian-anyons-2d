"""Run the original MATLAB code in matlab/ with GNU Octave, as the reference for the Python port.

The ED drivers are run unmodified, except that their parameter lines (WhichAnyon, N, Lx, Ly, tx, ty)
are substituted and the final `E = eig(full(H)); plot(E)` is replaced by a printout of H.

Compare one case from the command line (surface model N Lx Ly tx ty):
    python tests/matlab_reference.py torus Fibonacci 2 3 3 0 1
"""
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
MATLAB_DIR = ROOT / 'matlab'
OCTAVE = shutil.which('octave-cli') or shutil.which('octave')
DRIVERS = {'obc': 'HCAnyonsED2DLatticeOBC', 'torus': 'HCAnyonsEDonTorus'}

_PRINT_H = r"""
[r__, c__, v__] = find(H);
fprintf('BEGIN_H %d\n', size(H, 1));
fprintf('%d %d %.17g %.17g\n', [r__, c__, real(v__), imag(v__)].');
fprintf('END_H\n');
"""


def _quote(path):
    return str(path).replace("'", "''")


def _octave(statement, cwd):
    cmd = [OCTAVE, '--no-gui', '--quiet', '--norc', '--eval',
           f"addpath('{_quote(MATLAB_DIR)}'); {statement}"]
    proc = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True)
    if proc.returncode != 0:
        raise RuntimeError(f'Octave failed:\n{proc.stdout[-2000:]}\n{proc.stderr[-2000:]}')
    return proc.stdout


def run_octave(code):
    """Run a block of Octave code with the MATLAB folder on the path and return its output."""
    with tempfile.TemporaryDirectory() as tmp:
        script = Path(tmp) / 'reference_script.m'
        script.write_text(code)
        return _octave(f"run('{_quote(script)}');", cwd=tmp)


def patched_driver(surface, which_anyon, N, Lx, Ly, tx, ty):
    """Source of the MATLAB driver with the given parameters, printing H instead of plotting E."""
    name = DRIVERS[surface]
    src = (MATLAB_DIR / f'{name}.m').read_text()
    params = {'WhichAnyon': f"'{which_anyon}'", 'N': int(N), 'Lx': int(Lx), 'Ly': int(Ly),
              'tx': repr(float(tx)), 'ty': repr(float(ty))}
    for var, val in params.items():
        assignment = re.compile(rf'(?<![\w.]){var}\s*=(?!=)[^;\n]*;')
        if len(assignment.findall(src)) != 1:
            raise RuntimeError(f'{name}.m: expected exactly one assignment of {var}')
        src = assignment.sub(lambda m: f'{var} = {val};', src)
    eig_line = re.compile(r'^[ \t]*E\s*=\s*eig\(full\(H\)\)\s*;?[ \t]*$', re.M)
    plot_line = re.compile(r'^[ \t]*plot\(E\)\s*;?[ \t]*$', re.M)
    if len(eig_line.findall(src)) != 1 or len(plot_line.findall(src)) != 1:
        raise RuntimeError(f'{name}.m: expected one "E = eig(full(H))" and one "plot(E)" line')
    src = plot_line.sub('', eig_line.sub(lambda m: _PRINT_H, src))
    return src.replace(f'function {name}()', f'function {name}_reference()', 1)


def matlab_hamiltonian(surface, which_anyon, N, Lx, Ly, tx, ty):
    """Hamiltonian built by the original MATLAB driver, as a dense complex array."""
    name = DRIVERS[surface] + '_reference'
    with tempfile.TemporaryDirectory() as tmp:
        (Path(tmp) / f'{name}.m').write_text(patched_driver(surface, which_anyon, N, Lx, Ly, tx, ty))
        out = _octave(f'{name}();', cwd=tmp)
    lines = out[out.index('BEGIN_H'):].splitlines()
    dim = int(lines[0].split()[1])
    H = np.zeros((dim, dim), dtype=complex)
    for line in lines[1:]:
        if line.startswith('END_H'):
            break
        parts = line.split()
        if len(parts) == 4:  # an empty H prints one blank row
            H[int(parts[0]) - 1, int(parts[1]) - 1] = complex(float(parts[2]), float(parts[3]))
    return H


if __name__ == '__main__':
    sys.path.insert(0, str(ROOT))
    from python_anyons import build_hamiltonian_2d_obc, build_hamiltonian_on_torus

    surface, model, N, Lx, Ly, tx, ty = sys.argv[1:8]
    args = (model, int(N), int(Lx), int(Ly), float(tx), float(ty))
    H_matlab = matlab_hamiltonian(surface, *args)
    build = build_hamiltonian_2d_obc if surface == 'obc' else build_hamiltonian_on_torus
    H_python = build(*args).toarray()
    if H_matlab.shape != H_python.shape:
        sys.exit(f'Dimension mismatch: MATLAB {H_matlab.shape}, Python {H_python.shape}')
    diff = np.abs(H_matlab - H_python).max() if H_matlab.size else 0.0
    print(f'dim = {H_matlab.shape[0]}, max |H_matlab - H_python| = {diff:.2e}')
    print('MATLAB eigenvalues:', np.round(np.sort(np.linalg.eigvals(H_matlab)).real, 10))
