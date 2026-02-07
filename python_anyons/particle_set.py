def particle_set(which_anyon):
    if which_anyon == 'Fibonacci':
        return [0,1]
    if which_anyon == 'Ising':
        return [0, 0.5, 1]
    if which_anyon == 'HCB':
        return 'positive integers'
    if which_anyon == 'Fermion':
        return [0,1]
    raise ValueError(f'Unknown model: {which_anyon}')
