def total_quantum_dimension(which_anyon):
    if which_anyon == 'Fibonacci':
        phi = (1.0 + 5**0.5)/2.0
        return (1 + phi**2)**0.5
    if which_anyon == 'Ising':
        return (1 + 1 + 2)**0.5
    if which_anyon in ('HCB','Fermion'):
        return 1.0
    raise ValueError(f'Not supported: {which_anyon}')
