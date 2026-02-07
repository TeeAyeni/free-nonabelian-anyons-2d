import subprocess
import json
import re
import os
import sys
import numpy as np

# Ensure local package import works when running this script directly
# ROOT should point to the workspace root (parent of python_anyons)
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(__file__)))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)

from python_anyons.hc_anyons_ed_2d_obc import run_hc_anyons_ed_2d_obc

WORKDIR = os.path.dirname(os.path.dirname(__file__))
# WORKDIR currently points to the python_anyons package directory; set OCTAVE_CWD to workspace root
OCTAVE_CWD = ROOT


def run_octave_case(which_anyon='HCB', N=2, Lx=2, Ly=2):
    # Run the parameterised Octave driver HCAnyonsED2DLatticeOBC_param for a given case
    # Use format long g for high precision
    # Export variables as globals so the Octave function sees them
    # Call the original HCAnyonsED2DLatticeOBC but export globals so it uses them
    cmd_eval = (
        f"addpath(pwd); format long g; global WhichAnyon Lx Ly N tx ty; WhichAnyon='{which_anyon}'; N={N}; Lx={Lx}; Ly={Ly}; tx=1; ty=1; "
        "HCAnyonsED2DLatticeOBC; exit"
    )
    cmd = ['octave', '--eval', cmd_eval]
    proc = subprocess.run(cmd, cwd=OCTAVE_CWD, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    out = proc.stdout + '\n' + proc.stderr
    # Save raw Octave output for debugging (workspace root)
    fname = os.path.join(OCTAVE_CWD, f'regression_octave_raw_{which_anyon}_{N}_{Lx}x{Ly}.txt')
    with open(fname, 'w') as f:
        f.write(out)
    # parse the printed eigenvalues after 'E ='
    m = re.search(r"E\s*=([\s\S]*)$", out)
    if not m:
        nums = re.findall(r"[-+]?[0-9]*\.?[0-9]+(?:[eE][-+]?[0-9]+)?", out)
    else:
        block = m.group(1)
        nums = re.findall(r"[-+]?[0-9]*\.?[0-9]+(?:[eE][-+]?[0-9]+)?", block)
    vals = [float(x) for x in nums]
    return np.array(sorted(vals))


def run_python_case(which_anyon='HCB', N=2, Lx=2, Ly=2):
    E = run_hc_anyons_ed_2d_obc(which_anyon=which_anyon, N=N, Lx=Lx, Ly=Ly)
    return np.array(sorted(E.real))


def compare(e_oct, e_py, tol=1e-6):
    if e_oct.shape != e_py.shape:
        return False, {'reason': 'shape_mismatch', 'oct_shape': e_oct.shape, 'py_shape': e_py.shape}
    diff = np.abs(e_oct - e_py)
    ok = np.all(diff < tol)
    return ok, {'max_diff': float(diff.max()), 'diffs': diff.tolist()}


if __name__ == '__main__':
    # Define test cases: list of (which_anyon, N, Lx, Ly)
    # Add Ising and Fibonacci small cases for cross-language regression
    cases = [ ('HCB', 2, 2, 2), ('HCB', 2, 3, 2), ('Ising', 2, 2, 2), ('Fibonacci', 2, 2, 2) ]
    all_results = {}
    for which_anyon, N, Lx, Ly in cases:
        print(f'Running Octave case: {which_anyon}, N={N}, Lx={Lx}, Ly={Ly}...')
        e_oct = run_octave_case(which_anyon, N, Lx, Ly)
        print('Octave eigenvalues:', e_oct)
        print('Running Python port...')
        e_py = run_python_case(which_anyon, N, Lx, Ly)
        print('Python eigenvalues:', e_py)
        ok, info = compare(e_oct, e_py, tol=1e-6)
        key = f'{which_anyon}_{N}_{Lx}x{Ly}'
        all_results[key] = {'ok': bool(ok), 'info': info, 'eigen_octave': e_oct.tolist(), 'eigen_python': e_py.tolist()}
        print('REGRESSION PASS' if ok else 'REGRESSION FAIL')
    out_file = os.path.join(WORKDIR, 'regression_result.json')
    with open(out_file, 'w') as f:
        json.dump(all_results, f, indent=2)
    print('Details saved to', out_file)
