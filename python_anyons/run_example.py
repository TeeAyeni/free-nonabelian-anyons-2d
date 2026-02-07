from .hc_anyons_ed_2d_obc import run_hc_anyons_ed_2d_obc

if __name__ == '__main__':
    E = run_hc_anyons_ed_2d_obc(which_anyon='HCB', N=2, Lx=2, Ly=2)
    print('Eigenvalues:')
    print(E)
