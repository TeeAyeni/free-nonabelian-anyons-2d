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
    if which_anyon.startswith('HC'):
        # a may be tuple (anyon, abelian)
        aa = a[0]
        return qd(which_anyon[2:], aa) if False else ( (1.0 if aa in (0,1) else 2**0.5) if which_anyon=='HCIsing' else 1.0)
    raise ValueError(f'qd not implemented for {which_anyon}')
