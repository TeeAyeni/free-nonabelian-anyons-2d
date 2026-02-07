from .fuse import fuse_anyons
from .fmatrix import F
from .rmatrix import R

def B(which_anyon, a,b,c,d,e,f):
    g = fuse_anyons(which_anyon, b, c)
    braidAmp = 0
    for j in g:
        braidAmp += F(which_anyon, a,b,c,d,e,j) * R(which_anyon, b, c, j) * complex(F(which_anyon, a,b,c,d,f,j)).conjugate()
    return braidAmp
