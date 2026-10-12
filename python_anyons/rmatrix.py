from cmath import exp
from math import pi
from .helpers import HYBRID_BASE, is_splitting_vertex

def R(which_anyon, a, b, c):
    if which_anyon in HYBRID_BASE:
        if not is_splitting_vertex(which_anyon, c, a, b):
            return 0
        return R(HYBRID_BASE[which_anyon], a[0], b[0], c[0])
    if which_anyon == 'Ising':
        if not is_splitting_vertex('Ising', c, a, b):
            return 0
        if [a,b,c] == [0.5,0.5,0]:
            return exp(-1j*pi/8)
        if [a,b,c] == [0.5,0.5,1]:
            return exp(1j*3*pi/8)
        if [a,b,c] in ([0.5,1,0.5],[1,0.5,0.5]):
            return exp(-1j*pi/2)
        if [a,b,c] == [1,1,0]:
            return -1
        return 1
    if which_anyon == 'Fibonacci':
        if not is_splitting_vertex('Fibonacci', c, a, b):
            return 0
        if [a,b,c] == [1,1,0]:
            return exp(-1j*4*pi/5)
        if [a,b,c] == [1,1,1]:
            return exp(1j*3*pi/5)
        return 1
    if which_anyon == 'HCB':
        return 1 if is_splitting_vertex('HCB', c, a, b) else 0
    if which_anyon == 'Fermion':
        if is_splitting_vertex('Fermion', c, a, b):
            return -1 if [a,b,c]==[1,1,0] else 1
        return 0
    raise NotImplementedError(f'R not implemented for {which_anyon}')
