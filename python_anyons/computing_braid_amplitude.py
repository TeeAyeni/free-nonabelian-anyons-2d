from .bmatrix import B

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
