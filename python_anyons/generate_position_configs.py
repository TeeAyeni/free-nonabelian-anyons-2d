import itertools

def generate_position_configs_on_1d_lattice_hcb(N, L):
    """Generate all ordered position configurations for N hard-core particles on L sites.
    Positions are 1-based (to match MATLAB). Returns list of tuples.
    """
    if N == 0:
        return [()]
    # choose N distinct sites out of L, sorted ascending
    return [tuple(c) for c in itertools.combinations(range(1, L+1), N)]
