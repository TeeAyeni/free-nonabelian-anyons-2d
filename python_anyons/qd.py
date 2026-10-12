from .helpers import HYBRID_BASE


def qd(which_anyon, a, level_k=None):
    """Quantum dimension of charge a for given model."""
    if which_anyon == 'Fibonacci':
        if a == 0:
            return 1.0
        else:
            return (1.0 + 5**0.5) / 2.0
    if which_anyon == 'Ising':
        if a == 0 or a == 1:
            return 1.0
        else:
            return 2**0.5
    if which_anyon in ('HCB', 'Fermion'):
        return 1.0
    if which_anyon in HYBRID_BASE:
        # a is an (anyonic, abelian) tuple; only the anyonic part has a nontrivial dimension
        return qd(HYBRID_BASE[which_anyon], a[0])
    raise ValueError(f'qd not implemented for {which_anyon}')
