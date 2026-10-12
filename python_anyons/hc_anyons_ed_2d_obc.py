import numpy as np
from scipy import sparse
from .generate_position_configs import generate_position_configs_on_1d_lattice_hcb
from .generate_fusion_basis import generate_fusion_basis
from .lin_index_hcb import linear_index_hcb
from .computing_braid_amplitude import computing_braid_amplitude_obc


def build_hamiltonian_2d_obc(which_anyon='HCB', N=2, Lx=2, Ly=2, tx=1.0, ty=1.0):
    """Sparse hopping Hamiltonian of HCAnyonsED2DLatticeOBC.m (same basis ordering as MATLAB)."""
    L = Lx * Ly
    if which_anyon == 'Ising':
        anyon_charge = 0.5
        c0 = 0
        c = 0
    elif which_anyon == 'Fibonacci':
        anyon_charge = 1
        c0 = 0
        c = 0
    elif which_anyon == 'HCB':
        anyon_charge = 1
        c0 = 0
        c = N
    elif which_anyon == 'Fermion':
        anyon_charge = 1
        c0 = 0
        c = N % 2  # fermion parity is conserved, not the particle number
    else:
        raise ValueError(f'Unsupported model: {which_anyon}')

    # generate linear position configs
    LinConfigs = generate_position_configs_on_1d_lattice_hcb(N, L)
    FusionConfigs = generate_fusion_basis(which_anyon, c0, anyon_charge, N, c)

    dimC = len(LinConfigs)
    dimF = len(FusionConfigs)
    dim = dimC * dimF
    H = sparse.lil_matrix((dim, dim), dtype=np.complex128)

    # helper to convert LC tuple to list for passing
    for k, C in enumerate(FusionConfigs, start=1):
        for k1, C1 in enumerate(FusionConfigs, start=1):
            for j, LC in enumerate(LinConfigs, start=1):
                # compute hopping outputs
                NewLinConfigs, ParticleOldNum, ParticleNewNum, DirectionMoved, PathInfo = apply_hopping_operator(LC, Lx, Ly)
                for m_idx, LC1 in enumerate(NewLinConfigs):
                    ni = ParticleOldNum[m_idx]
                    nf = ParticleNewNum[m_idx]
                    axis, direc = DirectionMoved[m_idx]
                    numPatAbove, numPatBelow = PathInfo[m_idx]
                    j1 = linear_index_hcb(LC1, LinConfigs)
                    B_op = [anyon_charge, ni, numPatAbove, numPatBelow, nf]
                    bAmp = computing_braid_amplitude_obc(which_anyon, list(C1), B_op, list(C)) if which_anyon!='HCB' else 1.0
                    i = (j-1)*dimF + k
                    i1 = (j1-1)*dimF + k1
                    if axis == 1:
                        H[i1-1, i-1] = H[i1-1, i-1] - tx * bAmp
                    elif axis == 2:
                        H[i1-1, i-1] = H[i1-1, i-1] - ty * bAmp
    return H.tocsr()


def run_hc_anyons_ed_2d_obc(which_anyon='HCB', N=2, Lx=2, Ly=2, tx=1.0, ty=1.0):
    """Sorted eigenvalues of the OBC Hamiltonian (MATLAB: E = eig(full(H)))."""
    H = build_hamiltonian_2d_obc(which_anyon, N, Lx, Ly, tx, ty)
    E = np.linalg.eigvals(H.toarray())
    return np.sort(E)


def apply_hopping_operator(LC, Lx, Ly):
    # LC is a tuple of positions (1-based). Produce same outputs as MATLAB ApplyHoppingOperator
    N = len(LC)
    # occupancy matrix M with shape (Ly, Lx) indexed as M[y-1][x-1]
    M = [[0]*Lx for _ in range(Ly)]
    for pos in LC:
        x = ((pos-1)//Ly) + 1
        y = ((pos-1)%Ly) + 1
        M[y-1][x-1] = 1
    NewLinConfigs = []
    ParticleOldNum = []
    ParticleNewNum = []
    DirectionMoved = []
    PathInfo = []
    for i in range(N):
        ri = LC[i]
        xi = ((ri-1)//Ly) + 1
        yi = ((ri-1)%Ly) + 1
        # positive x
        xi1, yi1 = xi+1, yi
        if xi1 <= Lx and M[yi1-1][xi1-1] == 0:
            Mi = [row[:] for row in M]
            Mi[yi-1][xi-1] = 0
            Mi[yi1-1][xi1-1] = 1
            # Build LC1 as sorted linear indices (column-major), to match MATLAB find order
            LC1_list = []
            for yy in range(1, Ly+1):
                for xx in range(1, Lx+1):
                    if Mi[yy-1][xx-1] == 1:
                        LC1_list.append((xx-1)*Ly + yy)
            LC1_list.sort()
            LC1 = tuple(LC1_list)
            # new particle number is index where position equals new li
            li = (xi1-1)*Ly + yi1
            iNewNum = LC1.index(li) + 1
            NewLinConfigs.append(LC1)
            DirectionMoved.append((1, +1))
            ParticleOldNum.append(i+1)
            ParticleNewNum.append(iNewNum)
            PA = sum(M[y][xi-1] for y in range(yi, Ly)) if yi<Ly else 0
            PB = sum(M[y][xi1-1] for y in range(0, yi-1)) if yi>1 else 0
            PathInfo.append((PA, PB))
        # negative x
        xi1 = xi-1; yi1 = yi
        if xi1 >= 1 and M[yi1-1][xi1-1] == 0:
            Mi = [row[:] for row in M]
            Mi[yi-1][xi-1] = 0
            Mi[yi1-1][xi1-1] = 1
            # ensure order matches MATLAB find (column-major)
            LC1_list = []
            for yy in range(1, Ly+1):
                for xx in range(1, Lx+1):
                    if Mi[yy-1][xx-1] == 1:
                        LC1_list.append((xx-1)*Ly + yy)
            LC1_list.sort()
            LC1 = tuple(LC1_list)
            li = (xi1-1)*Ly + yi1
            iNewNum = LC1.index(li) + 1
            NewLinConfigs.append(LC1)
            DirectionMoved.append((1, -1))
            ParticleOldNum.append(i+1)
            ParticleNewNum.append(iNewNum)
            PA = sum(M[y][xi1-1] for y in range(yi, Ly)) if yi<Ly else 0
            PB = sum(M[y][xi-1] for y in range(0, yi-1)) if yi>1 else 0
            PathInfo.append((PA, PB))
        # positive y
        xi1 = xi; yi1 = yi+1
        if yi1 <= Ly and M[yi1-1][xi1-1] == 0:
            Mi = [row[:] for row in M]
            Mi[yi-1][xi-1] = 0
            Mi[yi1-1][xi1-1] = 1
            LC1_list = []
            for yy in range(1, Ly+1):
                for xx in range(1, Lx+1):
                    if Mi[yy-1][xx-1] == 1:
                        LC1_list.append((xx-1)*Ly + yy)
            LC1_list.sort()
            LC1 = tuple(LC1_list)
            li = (xi1-1)*Ly + yi1
            iNewNum = LC1.index(li) + 1
            NewLinConfigs.append(LC1)
            DirectionMoved.append((2, +1))
            ParticleOldNum.append(i+1)
            ParticleNewNum.append(iNewNum)
            PathInfo.append((0,0))
        # negative y
        xi1 = xi; yi1 = yi-1
        if yi1 >= 1 and M[yi1-1][xi1-1] == 0:
            Mi = [row[:] for row in M]
            Mi[yi-1][xi-1] = 0
            Mi[yi1-1][xi1-1] = 1
            LC1_list = []
            for yy in range(1, Ly+1):
                for xx in range(1, Lx+1):
                    if Mi[yy-1][xx-1] == 1:
                        LC1_list.append((xx-1)*Ly + yy)
            LC1_list.sort()
            LC1 = tuple(LC1_list)
            li = (xi1-1)*Ly + yi1
            iNewNum = LC1.index(li) + 1
            NewLinConfigs.append(LC1)
            DirectionMoved.append((2, -1))
            ParticleOldNum.append(i+1)
            ParticleNewNum.append(iNewNum)
            PathInfo.append((0,0))
    return NewLinConfigs, ParticleOldNum, ParticleNewNum, DirectionMoved, PathInfo
