def conjugate_charge(which_anyon, charge):
    if which_anyon in ('Fibonacci', 'Ising'):
        return charge
    if which_anyon in ('HCB', 'Fermion'):
        return -charge
    raise ValueError(f'Unsupported model: {which_anyon}')