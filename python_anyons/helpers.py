from .fuse import fuse_anyons

def is_splitting_vertex(which_anyon, c, a, b):
    """Return True if c is contained in fuse_anyons(a,b)"""
    outs = fuse_anyons(which_anyon, a, b)
    # Handle tuple comparisons for HC models
    return any((out == c) for out in outs)
