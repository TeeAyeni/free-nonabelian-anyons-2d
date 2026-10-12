# Free non-Abelian anyons in 2D

Exact diagonalisation of hard-core anyons hopping on an `Lx × Ly` square lattice, with open boundaries or on a torus. Supported anyon models: Fibonacci, Ising, hard-core bosons (`HCB`) and fermions.

This code was used for [Kirchner *et al.*, Phys. Rev. B **107**, 195129 (2023)](https://doi.org/10.1103/PhysRevB.107.195129); see [Citation](#citation).

| Path | Contents |
|---|---|
| [`python_anyons/`](python_anyons) | Python package (main code) |
| [`tests/`](tests) | Tests, including parity checks against the MATLAB code |
| [`matlab/`](matlab) | Original MATLAB code, archived for provenance |

The Python package is a port of the original MATLAB code and reproduces its Hamiltonians entry by entry (see [Verification](#verification)).

## Installation

Requires Python 3.9 or later.

```bash
git clone https://github.com/TeeAyeni/free-nonabelian-anyons-2d.git
cd free-nonabelian-anyons-2d
python -m venv .venv
source .venv/bin/activate
pip install -e ".[test]"
```

## Usage

```bash
python -m python_anyons.run_example
```

This runs both drivers with the default parameters of the MATLAB drivers. To choose your own parameters:

```python
from python_anyons import run_hc_anyons_ed_on_torus, build_hamiltonian_on_torus

# sorted eigenvalues: 2 Fibonacci anyons on a 3x3 torus
E = run_hc_anyons_ed_on_torus(which_anyon='Fibonacci', N=2, Lx=3, Ly=3, tx=0.0, ty=1.0)

# the Hamiltonian as a scipy.sparse matrix, e.g. for scipy.sparse.linalg.eigsh
H = build_hamiltonian_on_torus(which_anyon='Ising', N=2, Lx=3, Ly=3, tx=1.0, ty=1.0)
```

| Function | Boundary | `which_anyon` |
|---|---|---|
| `run_hc_anyons_ed_2d_obc`, `build_hamiltonian_2d_obc` | open | `'Fibonacci'`, `'Ising'`, `'HCB'`, `'Fermion'` |
| `run_hc_anyons_ed_on_torus`, `build_hamiltonian_on_torus` | torus | `'Fibonacci'`, `'Ising'` |

All four take `which_anyon`, `N` (number of anyons), `Lx`, `Ly` (lattice size) and `tx`, `ty` (hopping amplitudes along x and y). `run_*` returns the sorted eigenvalues (MATLAB's `E = eig(full(H))`); `build_*` returns `H` in the same basis order as MATLAB.

## MATLAB code (archived)

`matlab/` holds the original MATLAB implementation, kept for provenance and used as the reference in the tests. Its only change is the `'Fermion'` total charge, now `mod(N, 2)` instead of `N`. To run it, go to `matlab/` in MATLAB (or GNU Octave), set `WhichAnyon`, `N`, `Lx`, `Ly`, `tx` and `ty` at the top of a driver, and run it:

```matlab
HCAnyonsED2DLatticeOBC   % open boundaries
HCAnyonsEDonTorus        % torus
```

Each driver builds `H`, computes `E = eig(full(H))` and plots `E`.

## Verification

[`tests/test_matlab_parity.py`](tests/test_matlab_parity.py) runs the code in `matlab/` with GNU Octave and checks that Python reproduces it to `1e-12`:

- every fusion rule, F, R and B symbol, quantum dimension and generalised S-matrix of each model;
- the fusion-tree and position bases;
- the full Hamiltonian of both drivers for 1–4 anyons on several lattices, with `tx ≠ ty` and with the MATLAB defaults.

The MATLAB drivers run unchanged: only their parameter lines are substituted, and `H` is printed instead of plotted. Comparing whole matrices, rather than spectra, also catches errors that leave the spectrum unchanged, such as complex conjugation of `H`.

```bash
brew install octave          # macOS; on Ubuntu: sudo apt-get install octave
pytest                       # MATLAB parity tests are skipped if Octave is missing
```

To check a single case (`surface model N Lx Ly tx ty`):

```bash
python tests/matlab_reference.py torus Fibonacci 2 3 3 0 1
```

## Notes

- Only hopping is implemented; there are no interactions.
- Sites are numbered column by column, `(x - 1)*Ly + y`, and anyons are ordered along this path. The basis state with position configuration `j` and fusion tree `k` has index `(j - 1)*dimF + k`, where `dimF` is the number of fusion trees.
- The torus uses the X-cycle loop basis.
- `'HCB'` conserves the particle number (total charge `N`); `'Fermion'` conserves the fermion parity (total charge `N mod 2`) and gives free spinless fermions.
- Fermions are not supported on the torus, and the anyonic construction does not apply to them. The fermion `ψ` has trivial monodromy with every charge, including itself (`(R^{ψψ}_1)² = 1`), so the S-matrix of `{1, ψ}` is singular (`S ∝ [[1, 1], [1, 1]]`). The S-matrix therefore cannot change the loop basis between the two cycles of the torus. On a torus, fermions are labelled by their boundary conditions (spin structure) instead.

## Citation

If you use this code, please cite:

N. Kirchner, D. Millar, B. M. Ayeni, A. Smith, J. K. Slingerland and F. Pollmann, *Numerical simulation of non-Abelian anyons*, [Phys. Rev. B **107**, 195129 (2023)](https://doi.org/10.1103/PhysRevB.107.195129).

The results in the paper were produced with this code, or with a slight variant that uses a different flux-loop convention for an anyon winding around the long cycle of the torus.

```bibtex
@article{Kirchner2023,
  title   = {Numerical simulation of non-Abelian anyons},
  author  = {Kirchner, Nico and Millar, Darragh and Ayeni, Babatunde M. and Smith, Adam and Slingerland, Joost K. and Pollmann, Frank},
  journal = {Phys. Rev. B},
  volume  = {107},
  number  = {19},
  pages   = {195129},
  year    = {2023},
  doi     = {10.1103/PhysRevB.107.195129}
}
```

## License

[MIT](LICENSE)
