from cmath import exp
from math import pi
from .helpers import is_splitting_vertex

def R(which_anyon, a, b, c):
    # Hybrid HC* models: accept tuple-charges (anyon,abelian)
    if which_anyon.startswith('HC'):
        base = which_anyon[2:]
        # normalize common short names
        if base in ('Fib', 'HCFib'):
            base = 'Fibonacci'
        a_any, _ = a[0], a[1]
        b_any, _ = b[0], b[1]
        c_any, _ = c[0], c[1]
        # basic splitting check for the anyonic part
        if not is_splitting_vertex(base, c_any, a_any, b_any):
            return 0
        # compute anyonic phase
        if base == 'Ising':
            if [a_any, b_any, c_any] == [0.5, 0.5, 0]:
                return exp(-1j * pi / 8)
            if [a_any, b_any, c_any] == [0.5, 0.5, 1]:
                return exp(1j * 3 * pi / 8)
            if [a_any, b_any, c_any] in ([0.5, 1, 0.5], [1, 0.5, 0.5]):
                return exp(-1j * pi / 2)
            if [a_any, b_any, c_any] == [1, 1, 0]:
                return -1
            return 1
        if base == 'Fibonacci':
            if [a_any, b_any, c_any] == [1, 1, 0]:
                return exp(-1j * 4 * pi / 5)
            if [a_any, b_any, c_any] == [1, 1, 1]:
                return exp(1j * 3 * pi / 5)
            return 1
        if base == 'Fermion':
            if [a_any, b_any, c_any] == [1, 1, 0]:
                return -1
            return 1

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
