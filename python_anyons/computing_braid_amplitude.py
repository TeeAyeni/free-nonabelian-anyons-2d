from .bmatrix import B
from .conjugate_charge import conjugate_charge
from .fmatrix import F
from .generate_fusion_basis import generate_fusion_basis
from .generalised_smatrix import generalised_smatrix
from .rmatrix import R

def computing_braid_amplitude_obc(which_anyon, C1, B_op, C):
    # B_op: [a, ni, numPatAbove, numPatBelow, nf]
    a = B_op[0]
    ni = B_op[1]
    nf = B_op[4]
    if ni <= nf:
        return forward_braid_amplitude(which_anyon, C1, B_op, C)
    else:
        # swap and take conjugate
        B_op2 = [a, nf, B_op[2], B_op[3], ni]
        return complex(forward_braid_amplitude(which_anyon, C, B_op2, C1)).conjugate()


def forward_braid_amplitude(which_anyon, C1, B_op, C):
    a, ni, ka, kb, nf = B_op
    if (nf - ni) != (ka + kb):
        raise ValueError('Inconsistent braid operator')
    Np1 = len(C)
    bAmp = 0
    # check prefix and suffix
    if C1[:ni] == C[:ni] and C1[nf:] == C[nf:]:
        bAmp = 1
        for j in range(1, ka+1):
            a1 = C1[ni + j - 2]
            a2 = a; a3 = a
            a4 = C[ni + j]
            a5 = C[ni + j -1]
            a6 = C1[ni + j -1]
            bAmp *= B(which_anyon, a1, a2, a3, a4, a5, a6)
        for j in range(1, kb+1):
            a1 = C1[ni + ka + j - 2]
            a2 = a; a3 = a
            a4 = C[ni + ka + j]
            a5 = C[ni + ka + j -1]
            a6 = C1[ni + ka + j -1]
            bAmp *= complex(B(which_anyon, a1, a2, a3, a4, a6, a5)).conjugate()
    return bAmp


def computing_braid_amplitude_torus(which_anyon, C1, B_op, C, particle_types):
    ni = B_op[1]
    nf = B_op[4]
    bdry = B_op[5]
    direc = B_op[7]

    if ni < nf:
        if bdry == 0:
            return forward_braid_amplitude(which_anyon, C1, B_op[:5], C)
        return forward_braid_amplitude_boundary(which_anyon, C1, B_op, C, particle_types)

    if ni > nf:
        B_op2 = list(B_op)
        B_op2[1] = nf
        B_op2[4] = ni
        if bdry == 0:
            return complex(forward_braid_amplitude(which_anyon, C, B_op2[:5], C1)).conjugate()
        if bdry == 1 and direc == 1:
            return complex(
                forward_braid_amplitude_boundary(which_anyon, C, B_op2, C1, particle_types)
            ).conjugate()
        raise ValueError('Unsupported boundary braid direction for ni > nf')

    if bdry == 0:
        return forward_braid_amplitude(which_anyon, C1, B_op[:5], C)
    if direc == -1:
        return forward_braid_amplitude_boundary(which_anyon, C1, B_op, C, particle_types)
    if direc == 1:
        return complex(
            forward_braid_amplitude_boundary(which_anyon, C, B_op, C1, particle_types)
        ).conjugate()
    raise ValueError('Unsupported boundary braid direction for ni == nf')


def forward_braid_amplitude_boundary(which_anyon, C1, B_op, C, particle_types):
    a = B_op[0]
    num_anyons = len(C) - 1
    axis = B_op[6]

    if axis == 1:
        fusion_configs = []
        for loop_charge in particle_types:
            fusion_configs.extend(
                generate_fusion_basis(which_anyon, loop_charge, a, num_anyons, loop_charge)
            )

        b_amp = 0j
        for config_left in fusion_configs:
            for config_right in fusion_configs:
                q1 = loop_basis_transform_amplitude(
                    which_anyon, C, config_left, a, particle_types
                )
                q2 = complex(
                    loop_basis_transform_amplitude(
                        which_anyon, C1, config_right, a, particle_types
                    )
                ).conjugate()
                th = forward_braid_amplitude_of_conjugate_axis_and_loop(
                    which_anyon, config_right, B_op, config_left
                )
                b_amp += th * q1 * q2
        return b_amp

    if axis == 2:
        return forward_braid_amplitude_of_conjugate_axis_and_loop(which_anyon, C1, B_op, C)

    raise ValueError(f'Unsupported axis: {axis}')


def forward_braid_amplitude_of_conjugate_axis_and_loop(which_anyon, C1, B_op, C):
    a = B_op[0]
    ni = B_op[1]
    nf = B_op[4]
    ka = B_op[2]
    kb = B_op[3]

    if (nf - ni) != (ka + kb):
        raise ValueError('Inconsistent braid operator')

    b_amp = 0j
    if C1[:ni] == C[:ni] and C1[nf:] == C[nf:]:
        b_amp = 1
        for j in range(1, kb + 1):
            a1 = C1[ni + j - 2]
            a2 = a
            a3 = a
            a4 = C[ni + j]
            a5 = C[ni + j - 1]
            a6 = C1[ni + j - 1]
            b_amp *= complex(B(which_anyon, a1, a2, a3, a4, a6, a5)).conjugate()

        e = C[ni + kb]
        ec = conjugate_charge(which_anyon, e)
        f = C1[ni + kb - 1]
        fc = conjugate_charge(which_anyon, f)
        b_amp *= R(which_anyon, a, ec, fc) * R(which_anyon, ec, a, fc)
    return b_amp


def loop_basis_transform_amplitude(which_anyon, C, C1, a, particle_types):
    num_anyons = len(C) - 1
    fusion_configs = []

    for loop_charge in particle_types:
        partial_configs = generate_fusion_basis(which_anyon, a, a, num_anyons - 1, loop_charge)
        if not partial_configs:
            continue
        if len(partial_configs[0]) == 1:
            fusion_configs.extend([row[:] for row in partial_configs])
        else:
            fusion_configs.extend([row[1:] for row in partial_configs])

    amp = 0j
    c_n = C[-1]
    c_n1 = C1[-1]
    for config_mid in fusion_configs:
        c_nm1 = config_mid[-1]
        f_amp = global_f_move_amplitude(which_anyon, C, config_mid, a)
        f_i_amp = complex(global_f_move_amplitude(which_anyon, C1, config_mid, a)).conjugate()
        s_val = generalised_smatrix(which_anyon, c_n, c_n1, c_nm1)
        amp += f_amp * s_val * f_i_amp
    return amp


def global_f_move_amplitude(which_anyon, C, C_mid, a):
    reduced_C = C[1:]
    num_anyons = len(reduced_C)

    if num_anyons == 1:
        c_n = reduced_C[-1]
        c_1 = reduced_C[0]
        c_2 = c_1
        c_mid_1 = C_mid[0]
        a1 = a
        a2 = 0
    else:
        c_n = reduced_C[-1]
        c_1 = reduced_C[0]
        c_2 = reduced_C[1]
        c_mid_1 = C_mid[0]
        a1 = a
        a2 = a

    amp = F(which_anyon, c_n, a1, a2, c_2, c_1, c_mid_1)
    for j in range(num_anyons - 2):
        c_j = C_mid[j]
        c_jp2 = reduced_C[j + 2]
        c_jp1 = reduced_C[j + 1]
        c_mid_jp1 = C_mid[j + 1]
        amp *= F(which_anyon, c_n, c_j, a, c_jp2, c_jp1, c_mid_jp1)
    return amp
