python_anyons
==============

This repository contains a Python port of MATLAB/Octave code for exact diagonalization
(ED) of hardcore non-Abelian anyons on a 2D lattice. It reproduces fusion rules, F/R/B
moves and provides drivers for HCAnyons ED (OBC).

Quick start
-----------

1. Create and activate a virtual environment (example):

```bash
python -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

2. Run unit tests (requires Octave for some regression tests):

```bash
# run all tests (some tests will skip if Octave is not installed)
python -m pytest -q
```

What is tested
--------------
- Pure-Python FRB consistency tests (no Octave required).
- B-matrix parity tests comparing Python and Octave outputs for selected channels.
- Small ED-driver regression tests that run Octave's `HCAnyonsED2DLatticeOBC` and compare
  eigenvalues to the Python driver for small (N=2, Lx=2, Ly=2) Ising and Fibonacci cases.

Files of interest
-----------------
- `python_anyons/hc_anyons_ed_2d_obc.py` — Python ED driver (OBC).
- `python_anyons/fmatrix.py`, `python_anyons/rmatrix.py`, `python_anyons/bmatrix.py` — anyon algebra.
- `python_anyons/regression/regression_harness.py` — harness that runs Octave and Python and compares results.
- `python_anyons/tests/` — pytest suite (FRB tests, B parity, ED-driver regression).

Notes
-----
- Octave is used as the authoritative numerical reference in regression tests. If Octave is not installed,
  Octave-dependent tests will be skipped automatically.
- The package currently implements Ising, Fibonacci, HCB, Fermion, and hybrid HC* variants.

Next steps
----------
- Expand test coverage to more hybrid channels and larger ED cases.
- Add CI configuration to run the fast test subset on every push.

