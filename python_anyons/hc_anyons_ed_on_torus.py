import numpy as np
from scipy import sparse

from .computing_braid_amplitude import computing_braid_amplitude_torus
from .generate_fusion_basis import generate_fusion_basis
from .generate_position_configs import generate_position_configs_on_1d_lattice_hcb
from .lin_index_hcb import linear_index_hcb
from .particle_set import particle_set


def build_hamiltonian_on_torus(
    which_anyon='Fibonacci', N=2, Lx=3, Ly=3, tx=0.0, ty=1.0
):
    """Sparse hopping Hamiltonian of HCAnyonsEDonTorus.m (same basis ordering as MATLAB)."""
    # Only Ising and Fibonacci: MATLAB's torus driver fails for HCB/Fermion, and the fermion S-matrix is singular (see README)
    if which_anyon == 'Ising':
        anyon_charge = 0.5
        particle_types = particle_set(which_anyon)
    elif which_anyon == 'Fibonacci':
        anyon_charge = 1
        particle_types = particle_set(which_anyon)
    else:
        raise ValueError(f'Unsupported torus model: {which_anyon}')

    fusion_configs = []
    for loop_charge in particle_types:
        fusion_configs.extend(
            generate_fusion_basis(which_anyon, loop_charge, anyon_charge, N, loop_charge)
        )

    lin_configs = generate_position_configs_on_1d_lattice_hcb(N, Lx * Ly)
    dim_c = len(lin_configs)
    dim_f = len(fusion_configs)
    dim = dim_c * dim_f
    hamiltonian = sparse.lil_matrix((dim, dim), dtype=np.complex128)

    for k, config in enumerate(fusion_configs, start=1):
        for k1, config_prime in enumerate(fusion_configs, start=1):
            for j, lin_config in enumerate(lin_configs, start=1):
                (
                    new_lin_configs,
                    particle_old_num,
                    particle_new_num,
                    direction_moved,
                    path_info,
                ) = apply_hopping_operator_pbc(lin_config, Lx, Ly)

                for m_idx, new_lin_config in enumerate(new_lin_configs):
                    ni = particle_old_num[m_idx]
                    nf = particle_new_num[m_idx]
                    axis, direc, bdry = direction_moved[m_idx]
                    num_pat_above, num_pat_below = path_info[m_idx]

                    j1 = linear_index_hcb(new_lin_config, lin_configs)
                    braid_op = [
                        anyon_charge,
                        ni,
                        num_pat_above,
                        num_pat_below,
                        nf,
                        bdry,
                        axis,
                        direc,
                    ]
                    b_amp = computing_braid_amplitude_torus(
                        which_anyon,
                        list(config_prime),
                        braid_op,
                        list(config),
                        particle_types,
                    )

                    i = (j - 1) * dim_f + k
                    i1 = (j1 - 1) * dim_f + k1
                    if axis == 1:
                        hamiltonian[i1 - 1, i - 1] += -tx * b_amp
                    elif axis == 2:
                        hamiltonian[i1 - 1, i - 1] += -ty * b_amp

    return hamiltonian.tocsr()


def run_hc_anyons_ed_on_torus(
    which_anyon='Fibonacci', N=2, Lx=3, Ly=3, tx=0.0, ty=1.0
):
    """Sorted eigenvalues of the torus Hamiltonian (MATLAB: E = eig(full(H)))."""
    hamiltonian = build_hamiltonian_on_torus(which_anyon, N, Lx, Ly, tx, ty)
    return np.sort(np.linalg.eigvals(hamiltonian.toarray()))


def apply_hopping_operator_pbc(lin_config, Lx, Ly):
    occupancy = _lin_config_to_occu_mat(lin_config, Lx, Ly)
    new_lin_configs = []
    particle_old_num = []
    particle_new_num = []
    direction_moved = []
    path_info = []

    for idx, site in enumerate(lin_config, start=1):
        xi = ((site - 1) // Ly) + 1
        yi = ((site - 1) % Ly) + 1

        xi1 = xi + 1
        yi1 = yi
        if xi1 <= Lx:
            if occupancy[yi1 - 1][xi1 - 1] == 0:
                occ_new = [row[:] for row in occupancy]
                occ_new[yi - 1][xi - 1] = 0
                occ_new[yi1 - 1][xi1 - 1] = 1
                new_config = _occu_mat_to_lin_config(occ_new, Lx, Ly)
                new_site = (xi1 - 1) * Ly + yi1
                new_num = new_config.index(new_site) + 1

                new_lin_configs.append(new_config)
                direction_moved.append((1, 1, 0))
                particle_old_num.append(idx)
                particle_new_num.append(new_num)

                num_above = sum(occupancy[y][xi - 1] for y in range(yi, Ly)) if yi < Ly else 0
                num_below = sum(occupancy[y][xi1 - 1] for y in range(0, yi - 1)) if yi > 1 else 0
                path_info.append((num_above, num_below))
        else:
            xi1 = 1
            if occupancy[yi1 - 1][xi1 - 1] == 0:
                occ_new = [row[:] for row in occupancy]
                occ_new[yi - 1][xi - 1] = 0
                occ_new[yi1 - 1][xi1 - 1] = 1
                new_config = _occu_mat_to_lin_config(occ_new, Lx, Ly)
                new_site = (xi1 - 1) * Ly + yi1
                new_num = new_config.index(new_site) + 1

                new_lin_configs.append(new_config)
                direction_moved.append((1, 1, 1))
                particle_old_num.append(idx)
                particle_new_num.append(new_num)
                path_info.append((0, abs(new_num - idx)))

        xi1 = xi - 1
        yi1 = yi
        if xi1 >= 1:
            if occupancy[yi1 - 1][xi1 - 1] == 0:
                occ_new = [row[:] for row in occupancy]
                occ_new[yi - 1][xi - 1] = 0
                occ_new[yi1 - 1][xi1 - 1] = 1
                new_config = _occu_mat_to_lin_config(occ_new, Lx, Ly)
                new_site = (xi1 - 1) * Ly + yi1
                new_num = new_config.index(new_site) + 1

                new_lin_configs.append(new_config)
                direction_moved.append((1, -1, 0))
                particle_old_num.append(idx)
                particle_new_num.append(new_num)

                num_above = sum(occupancy[y][xi1 - 1] for y in range(yi, Ly)) if yi < Ly else 0
                num_below = sum(occupancy[y][xi - 1] for y in range(0, yi - 1)) if yi > 1 else 0
                path_info.append((num_above, num_below))
        else:
            xi1 = Lx
            if occupancy[yi1 - 1][xi1 - 1] == 0:
                occ_new = [row[:] for row in occupancy]
                occ_new[yi - 1][xi - 1] = 0
                occ_new[yi1 - 1][xi1 - 1] = 1
                new_config = _occu_mat_to_lin_config(occ_new, Lx, Ly)
                new_site = (xi1 - 1) * Ly + yi1
                new_num = new_config.index(new_site) + 1

                new_lin_configs.append(new_config)
                direction_moved.append((1, -1, 1))
                particle_old_num.append(idx)
                particle_new_num.append(new_num)
                path_info.append((0, abs(new_num - idx)))

        xi1 = xi
        yi1 = yi + 1
        if yi1 <= Ly:
            if occupancy[yi1 - 1][xi1 - 1] == 0:
                occ_new = [row[:] for row in occupancy]
                occ_new[yi - 1][xi - 1] = 0
                occ_new[yi1 - 1][xi1 - 1] = 1
                new_config = _occu_mat_to_lin_config(occ_new, Lx, Ly)
                new_site = (xi1 - 1) * Ly + yi1
                new_num = new_config.index(new_site) + 1

                new_lin_configs.append(new_config)
                direction_moved.append((2, 1, 0))
                particle_old_num.append(idx)
                particle_new_num.append(new_num)
                path_info.append((0, 0))
        else:
            yi1 = 1
            if occupancy[yi1 - 1][xi1 - 1] == 0:
                occ_new = [row[:] for row in occupancy]
                occ_new[yi - 1][xi - 1] = 0
                occ_new[yi1 - 1][xi1 - 1] = 1
                new_config = _occu_mat_to_lin_config(occ_new, Lx, Ly)
                new_site = (xi1 - 1) * Ly + yi1
                new_num = new_config.index(new_site) + 1

                new_lin_configs.append(new_config)
                direction_moved.append((2, 1, 1))
                particle_old_num.append(idx)
                particle_new_num.append(new_num)
                path_info.append((0, abs(new_num - idx)))

        xi1 = xi
        yi1 = yi - 1
        if yi1 >= 1:
            if occupancy[yi1 - 1][xi1 - 1] == 0:
                occ_new = [row[:] for row in occupancy]
                occ_new[yi - 1][xi - 1] = 0
                occ_new[yi1 - 1][xi1 - 1] = 1
                new_config = _occu_mat_to_lin_config(occ_new, Lx, Ly)
                new_site = (xi1 - 1) * Ly + yi1
                new_num = new_config.index(new_site) + 1

                new_lin_configs.append(new_config)
                direction_moved.append((2, -1, 0))
                particle_old_num.append(idx)
                particle_new_num.append(new_num)
                path_info.append((0, 0))
        else:
            yi1 = Ly
            if occupancy[yi1 - 1][xi1 - 1] == 0:
                occ_new = [row[:] for row in occupancy]
                occ_new[yi - 1][xi - 1] = 0
                occ_new[yi1 - 1][xi1 - 1] = 1
                new_config = _occu_mat_to_lin_config(occ_new, Lx, Ly)
                new_site = (xi1 - 1) * Ly + yi1
                new_num = new_config.index(new_site) + 1

                new_lin_configs.append(new_config)
                direction_moved.append((2, -1, 1))
                particle_old_num.append(idx)
                particle_new_num.append(new_num)
                path_info.append((0, abs(new_num - idx)))

    return new_lin_configs, particle_old_num, particle_new_num, direction_moved, path_info


def _lin_config_to_occu_mat(lin_config, Lx, Ly):
    occupancy = [[0] * Lx for _ in range(Ly)]
    for site in lin_config:
        x = ((site - 1) // Ly) + 1
        y = ((site - 1) % Ly) + 1
        occupancy[y - 1][x - 1] = 1
    return occupancy


def _occu_mat_to_lin_config(occupancy, Lx, Ly):
    lin_config = []
    for x in range(1, Lx + 1):
        for y in range(1, Ly + 1):
            if occupancy[y - 1][x - 1] == 1:
                lin_config.append((x - 1) * Ly + y)
    return tuple(lin_config)