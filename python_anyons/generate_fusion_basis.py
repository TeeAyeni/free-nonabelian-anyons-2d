from .fuse import fuse_anyons

def generate_fusion_basis(which_anyon, c0, a, N, c):
    """Generate fusion basis Tn as list of lists. Mirrors MATLAB GenerateFusionBasis."""
    if N == 0:
        if c0 == c:
            return [[c]]
        return []
    if N < 0:
        raise ValueError('N must be non-negative')

    To = [[c0]]
    for i in range(1, N):
        Tn = []
        for row in To:
            ja = row[-1]
            outs = fuse_anyons(which_anyon, ja, a)
            for jab in outs:
                new = row + [jab]
                Tn.append(new)
        To = Tn
    # last fuse with a and filter final outcome == c
    Tn = []
    for row in To:
        ja = row[-1]
        outs = fuse_anyons(which_anyon, ja, a)
        for jab in outs:
            if jab == c:
                Tn.append(row + [jab])
    return Tn
