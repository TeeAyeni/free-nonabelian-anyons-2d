from .helpers import HYBRID_BASE, is_splitting_vertex

def F(which_anyon, aa, bb, cc, dd, ee, ff):
    # Implemented for Ising, Fibonacci, HCB, Fermion and the hybrid HC* models, as in MATLAB
    if which_anyon in HYBRID_BASE:
        ok = (is_splitting_vertex(which_anyon, ee, aa, bb) and is_splitting_vertex(which_anyon, ff, bb, cc) and
              is_splitting_vertex(which_anyon, dd, ee, cc) and is_splitting_vertex(which_anyon, dd, aa, ff))
        # when every vertex (abelian part included) is allowed, the phase is the anyonic F-symbol
        return F(HYBRID_BASE[which_anyon], aa[0], bb[0], cc[0], dd[0], ee[0], ff[0]) if ok else 0
    if which_anyon == 'HCB' or which_anyon == 'Fermion':
        return 1 if (is_splitting_vertex(which_anyon if which_anyon!='HCB' else 'HCB', ee, aa, bb) and
                     is_splitting_vertex(which_anyon if which_anyon!='HCB' else 'HCB', ff, bb, cc) and
                     is_splitting_vertex(which_anyon if which_anyon!='HCB' else 'HCB', dd, ee, cc) and
                     is_splitting_vertex(which_anyon if which_anyon!='HCB' else 'HCB', dd, aa, ff)) else 0
    if which_anyon == 'Ising':
        # reproduce special cases from MATLAB
        if [aa,bb,cc,dd] == [0.5,0.5,0.5,0.5]:
            p = 1.0/2**0.5
            if (ee == 0 and ff == 0) or (ee == 0 and ff == 1) or (ee == 1 and ff == 0):
                return p
            if [ee,ff] == [1,1]:
                return -p
        if [aa,bb,cc,dd] == [0.5,1,0.5,1] and [ee,ff] == [0.5,0.5]:
            return -1
        if [aa,bb,cc,dd] == [1,0.5,1,0.5] and [ee,ff] == [0.5,0.5]:
            return -1
        # default
        ok = (is_splitting_vertex('Ising', ee, aa, bb) and is_splitting_vertex('Ising', ff, bb, cc) and
              is_splitting_vertex('Ising', dd, ee, cc) and is_splitting_vertex('Ising', dd, aa, ff))
        return 1 if ok else 0
    if which_anyon == 'Fibonacci':
        p = (1.0 + 5**0.5)/2.0
        if [aa,bb,cc,dd] == [1,1,1,1]:
            if [ee,ff] == [0,0]:
                return 1.0/p
            if (ee == 0 and ff == 1) or (ee == 1 and ff == 0):
                return 1.0/(p**0.5)
            if [ee,ff] == [1,1]:
                return -1.0/p
        ok = (is_splitting_vertex('Fibonacci', ee, aa, bb) and is_splitting_vertex('Fibonacci', ff, bb, cc) and
              is_splitting_vertex('Fibonacci', dd, ee, cc) and is_splitting_vertex('Fibonacci', dd, aa, ff))
        return 1 if ok else 0
    raise NotImplementedError(f'F not implemented for {which_anyon}')
