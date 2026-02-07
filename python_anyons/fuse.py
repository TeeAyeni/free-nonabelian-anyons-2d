def fuse_anyons(which_anyon, a, b):
    """Return list of fusion outcomes for charges a and b under model which_anyon.
    For HCF* variants, returns list of tuples (anyon, abelian) as in MATLAB.
    """
    if which_anyon == 'Ising':
        # F matrix ordering: {0, 0.5, 1}
        # Use floats for 0.5
        F = {
            (0, 0): [0],
            (0, 0.5): [0.5],
            (0, 1): [1],
            (0.5, 0): [0.5],
            (0.5, 0.5): [0, 1],
            (0.5, 1): [0.5],
            (1, 0): [1],
            (1, 0.5): [0.5],
            (1, 1): [0],
        }
        return F.get((a, b), [])
    elif which_anyon == 'Fibonacci':
        if (a, b) == (0, 0):
            return [0]
        if (a, b) in ((0, 1), (1, 0)):
            return [1]
        if (a, b) == (1, 1):
            return [0, 1]
        return []
    elif which_anyon == 'HCB':
        # HCB: fusion is just addition (integer U(1) charge)
        return [a + b]
    elif which_anyon == 'Fermion':
        F = {
            (0, 0): [0],
            (0, 1): [1],
            (1, 0): [1],
            (1, 1): [0],
        }
        return F.get((a, b), [])
    elif which_anyon.startswith('HC'):
        # Hybrid: a and b are expected as (anyon, abelian)
        aa, za = a[0], a[1]
        bb, zb = b[0], b[1]
        # handle known anyonic fusion rules
        if which_anyon == 'HCIsing':
            base = fuse_anyons('Ising', aa, bb)
        elif which_anyon == 'HCFib':
            base = fuse_anyons('Fibonacci', aa, bb)
        elif which_anyon == 'HCFermion':
            base = fuse_anyons('Fermion', aa, bb)
        else:
            base = []
        # abelian part adds
        zab = za + zb
        return [(x, zab) for x in base]
    else:
        raise ValueError(f"Unknown anyon model: {which_anyon}")
