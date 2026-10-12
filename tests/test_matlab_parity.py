"""The Python port must reproduce the original MATLAB code in matlab/ (run with GNU Octave).

The driver tests compare full Hamiltonian matrices. This is stricter than comparing spectra, which
cannot detect errors such as a complex conjugation of H.
"""
import itertools
import random

import numpy as np
import pytest

from matlab_reference import OCTAVE, matlab_hamiltonian, run_octave
from python_anyons import build_hamiltonian_2d_obc, build_hamiltonian_on_torus
from python_anyons.bmatrix import B
from python_anyons.conjugate_charge import conjugate_charge
from python_anyons.fmatrix import F
from python_anyons.fuse import fuse_anyons
from python_anyons.generalised_smatrix import generalised_smatrix
from python_anyons.generate_fusion_basis import generate_fusion_basis
from python_anyons.generate_position_configs import generate_position_configs_on_1d_lattice_hcb
from python_anyons.lin_index_hcb import linear_index_hcb
from python_anyons.particle_set import particle_set
from python_anyons.qd import qd
from python_anyons.rmatrix import R
from python_anyons.total_qd import total_quantum_dimension

pytestmark = pytest.mark.skipif(OCTAVE is None, reason='GNU Octave is not installed')

CHARGES = {
    'Ising': [0, 0.5, 1],
    'Fibonacci': [0, 1],
    'HCB': [0, 1, 2, 3],
    'Fermion': [0, 1],
    'HCIsing': [(x, z) for x in (0, 0.5, 1) for z in (0, 1, 2)],
    'HCFib': [(x, z) for x in (0, 1) for z in (0, 1, 2)],
    'HCFermion': [(x, z) for x in (0, 1) for z in (0, 1, 2)],
}
SCALAR_MODELS = ['Ising', 'Fibonacci', 'HCB', 'Fermion']
SITE_CHARGE = {'Ising': 0.5, 'Fibonacci': 1, 'HCB': 1, 'Fermion': 1}

DRIVER_CASES = [
    # surface, model, N, Lx, Ly, tx, ty
    ('obc', 'Fibonacci', 2, 2, 2, 1.0, 1.0),  # defaults of HCAnyonsED2DLatticeOBC.m
    ('obc', 'Fibonacci', 3, 3, 3, 0.7, 1.3),
    ('obc', 'Fibonacci', 4, 3, 3, 0.7, 1.3),
    ('obc', 'Ising', 2, 3, 2, 0.7, 1.3),
    ('obc', 'Ising', 4, 2, 3, 0.7, 1.3),
    ('obc', 'HCB', 3, 3, 3, 0.7, 1.3),
    ('obc', 'HCB', 2, 1, 4, 0.7, 1.3),
    ('obc', 'HCB', 2, 4, 1, 0.7, 1.3),
    ('obc', 'Fermion', 1, 2, 3, 0.7, 1.3),
    ('obc', 'Fermion', 2, 3, 3, 0.7, 1.3),
    ('obc', 'Fermion', 3, 3, 3, 0.7, 1.3),
    ('torus', 'Fibonacci', 2, 3, 3, 0.0, 1.0),  # defaults of HCAnyonsEDonTorus.m
    ('torus', 'Fibonacci', 1, 3, 3, 0.7, 1.3),
    ('torus', 'Fibonacci', 2, 3, 2, 0.7, 1.3),
    ('torus', 'Fibonacci', 2, 2, 3, 0.7, 1.3),
    ('torus', 'Fibonacci', 3, 2, 3, 0.7, 1.3),
    ('torus', 'Ising', 2, 2, 2, 0.7, 1.3),
    ('torus', 'Ising', 2, 3, 2, 0.7, 1.3),
]


def ml(x):
    """MATLAB literal for a charge; hybrid (anyonic, abelian) charges are row vectors."""
    if isinstance(x, tuple):
        return '[' + ' '.join(repr(v) for v in x) + ']'
    return repr(x)


def matlab_eval(model, exprs):
    """Evaluate MATLAB expressions with WhichAnyon = model; None where MATLAB raises an error."""
    lines = [f"global WhichAnyon; WhichAnyon = '{model}';"]
    for k, expr in enumerate(exprs):
        lines.append(
            f"try; v__ = double({expr}); fprintf('{k} %d %d', size(v__, 1), size(v__, 2)); "
            f"fprintf(' %.17g %.17g', [real(v__(:)), imag(v__(:))].'); fprintf('\\n'); "
            f"catch; fprintf('{k} ERR\\n'); end"
        )
    results = {}
    for line in run_octave('\n'.join(lines)).splitlines():
        parts = line.split()
        if not parts or not parts[0].isdigit():
            continue
        if parts[1] == 'ERR':
            results[int(parts[0])] = None
            continue
        shape = (int(parts[1]), int(parts[2]))
        vals = np.array(parts[3:], dtype=float)
        results[int(parts[0])] = (vals[0::2] + 1j * vals[1::2]).reshape(shape, order='F')
    assert len(results) == len(exprs), 'Octave did not evaluate every expression'
    return [results[k] for k in range(len(exprs))]


def assert_matches_matlab(model, cases):
    """cases: (MATLAB expression, Python function, args). Values must agree to 1e-12."""
    reference = matlab_eval(model, [expr for expr, _, _ in cases])
    mismatches = []
    for (expr, fn, args), ref in zip(cases, reference):
        try:
            value = np.array(fn(*args), dtype=complex)
        except Exception as exc:  # noqa: BLE001
            value = exc
        if ref is None:
            # outside MATLAB's domain (MATLAB errors): Python may only return 0 or raise
            if not isinstance(value, Exception) and np.any(value != 0):
                mismatches.append((expr, 'MATLAB error', value))
        elif isinstance(value, Exception):
            mismatches.append((expr, ref, value))
        elif (value.size != ref.size or (value.ndim == 2 and value.shape != ref.shape)
              or not np.allclose(value.reshape(ref.shape), ref, rtol=0, atol=1e-12)):
            mismatches.append((expr, ref, value))
    assert not mismatches, f'{len(mismatches)} mismatches, e.g. {mismatches[:3]}'


def six_charge_arguments(model):
    """Arguments for F and B: all of them for plain models; a sample for the hybrid models."""
    charges = CHARGES[model]
    if model in SCALAR_MODELS:
        return list(itertools.product(charges, repeat=6))
    rng = random.Random(0)
    allowed = [
        (a, b, c, d, e, f)
        for a, b, c in itertools.product(charges, repeat=3)
        for e in fuse_anyons(model, a, b)
        for f in fuse_anyons(model, b, c)
        for d in fuse_anyons(model, e, c)
        if d in fuse_anyons(model, a, f)
    ]
    arbitrary = [tuple(rng.choice(charges) for _ in range(6)) for _ in range(300)]
    return rng.sample(allowed, min(300, len(allowed))) + arbitrary


@pytest.mark.parametrize('model', list(CHARGES))
def test_fusion_rules_and_symbols_match_matlab(model):
    charges = CHARGES[model]
    cases = []
    for a, b in itertools.product(charges, repeat=2):
        cases.append((f'FuseAnyons({ml(a)},{ml(b)})', fuse_anyons, (model, a, b)))
    for a, b, c in itertools.product(charges, repeat=3):
        cases.append((f'R({ml(a)},{ml(b)},{ml(c)})', R, (model, a, b, c)))
        if model in ('Ising', 'Fibonacci'):
            cases.append((f'GeneralisedSMatrix({ml(a)},{ml(b)},{ml(c)})', generalised_smatrix, (model, a, b, c)))
    for t in six_charge_arguments(model):
        args = ','.join(ml(x) for x in t)
        cases.append((f'F({args})', F, (model, *t)))
        cases.append((f'B({args})', B, (model, *t)))
    for a in charges:
        cases.append((f'qd({ml(a)})', qd, (model, a)))
        if model in SCALAR_MODELS:
            cases.append((f'ConjugateCharge({ml(a)})', conjugate_charge, (model, a)))
    if model in SCALAR_MODELS:
        cases.append((f"TotalQuantumDimension('{model}')", total_quantum_dimension, (model,)))
    if model in ('Ising', 'Fibonacci', 'Fermion'):
        cases.append((f"ParticleSet('{model}')", particle_set, (model,)))
    assert_matches_matlab(model, cases)


@pytest.mark.parametrize('model', SCALAR_MODELS)
def test_fusion_basis_matches_matlab(model):
    a = SITE_CHARGE[model]
    cases = [
        (f'GenerateFusionBasis({ml(c0)},{ml(a)},{n},{ml(c)})', generate_fusion_basis, (model, c0, a, n, c))
        for c0, c in itertools.product(CHARGES[model], repeat=2)
        for n in range(6)
    ]
    assert_matches_matlab(model, cases)


def test_position_basis_and_linear_index_match_matlab():
    cases = []
    for n in range(1, 5):
        for L in range(n, 9):
            configs = generate_position_configs_on_1d_lattice_hcb(n, L)
            cases.append((f'GeneratePositionConfigsOn1DLatticeHCB({n},{L})', lambda c: c, (configs,)))
            for config in configs:
                cases.append((f'LinearIndexHCB({list(config)},{L})', linear_index_hcb, (config, configs)))
    assert_matches_matlab('HCB', cases)


@pytest.mark.parametrize('surface, model, N, Lx, Ly, tx, ty', DRIVER_CASES)
def test_hamiltonian_matches_matlab(surface, model, N, Lx, Ly, tx, ty):
    H_matlab = matlab_hamiltonian(surface, model, N, Lx, Ly, tx, ty)
    build = build_hamiltonian_2d_obc if surface == 'obc' else build_hamiltonian_on_torus
    H_python = build(model, N, Lx, Ly, tx, ty).toarray()
    assert H_python.shape == H_matlab.shape
    assert H_matlab.any()
    np.testing.assert_allclose(H_python, H_matlab, rtol=0, atol=1e-12)
