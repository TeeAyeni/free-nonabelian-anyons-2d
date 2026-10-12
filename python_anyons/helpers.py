from .fuse import fuse_anyons

# Hybrid hard-core models: charges are (anyonic, abelian) tuples
HYBRID_BASE = {'HCIsing': 'Ising', 'HCFib': 'Fibonacci', 'HCFermion': 'Fermion'}


def is_splitting_vertex(which_anyon, c, a, b):
    """Return True if c is contained in fuse_anyons(a,b)"""
    outs = fuse_anyons(which_anyon, a, b)
    # Handle tuple comparisons for HC models
    return any((out == c) for out in outs)
