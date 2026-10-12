import numpy as np

from .hc_anyons_ed_2d_obc import run_hc_anyons_ed_2d_obc
from .hc_anyons_ed_on_torus import run_hc_anyons_ed_on_torus

if __name__ == '__main__':
    np.set_printoptions(precision=6, suppress=True)

    # default parameters of matlab/HCAnyonsED2DLatticeOBC.m
    E = run_hc_anyons_ed_2d_obc(which_anyon='Fibonacci', N=2, Lx=2, Ly=2, tx=1.0, ty=1.0)
    print('Open boundaries, 2 Fibonacci anyons on 2x2, eigenvalues:')
    print(E.real)

    # default parameters of matlab/HCAnyonsEDonTorus.m
    E = run_hc_anyons_ed_on_torus(which_anyon='Fibonacci', N=2, Lx=3, Ly=3, tx=0.0, ty=1.0)
    print('Torus, 2 Fibonacci anyons on 3x3, eigenvalues:')
    print(E.real)
