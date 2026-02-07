from .helpers import is_splitting_vertex


def _is_compatible(which, ee, aa, bb, ff, bb2, cc, dd):
    # helper to check the four splitting vertex conditions used in MATLAB
    return (is_splitting_vertex(which, ee, aa, bb) and
            is_splitting_vertex(which, ff, bb, cc) and
            is_splitting_vertex(which, dd, ee, cc) and
            is_splitting_vertex(which, dd, aa, ff))


def F(which_anyon, aa, bb, cc, dd, ee, ff):
    """Return F-move coefficient for specified anyon model.

    Arguments are charges; for hybrid HC* models charges are tuples (anyon, abelian).
    """
    # Handle hybrid HC* models first
    if which_anyon.startswith('HC'):
        base = which_anyon[2:]
        # normalize base names: HCFib -> Fibonacci
        if base in ('Fib', 'HCFib', 'Fibo'):
            base = 'Fibonacci'
        # unpack anyonic and abelian parts
        a, za = aa[0], aa[1]
        b, zb = bb[0], bb[1]
        c, zc = cc[0], cc[1]
        d, zd = dd[0], dd[1]
        e, ze = ee[0], ee[1]
        f, zf = ff[0], ff[1]

        # base compatibility
        pf = 0.0
        if _is_compatible(base, e, a, b, f, b, c, d):
            pf = 1.0

        # now multiply by anyonic nontrivial phase where applicable
        ppf = 1.0
        if base == 'Ising':
            if [a, b, c, d] == [0.5, 0.5, 0.5, 0.5]:
                p = 1.0 / (2 ** 0.5)
                if (e == 0 and f == 0) or (e == 0 and f == 1) or (e == 1 and f == 0):
                    ppf = p
                elif [e, f] == [1, 1]:
                    ppf = -p
            elif [a, b, c, d] == [0.5, 1, 0.5, 1] and [e, f] == [0.5, 0.5]:
                ppf = -1
            elif [a, b, c, d] == [1, 0.5, 1, 0.5] and [e, f] == [0.5, 0.5]:
                ppf = -1
        elif base == 'Fibonacci':
            p = (1.0 + 5 ** 0.5) / 2.0
            if [a, b, c, d] == [1, 1, 1, 1]:
                if [e, f] == [0, 0]:
                    ppf = 1.0 / p
                elif (e == 0 and f == 1) or (e == 1 and f == 0):
                    ppf = 1.0 / (p ** 0.5)
                elif [e, f] == [1, 1]:
                    ppf = -1.0 / p

        return pf * ppf

    # Non-hybrid models
    if which_anyon == 'HCB' or which_anyon == 'Fermion':
        return 1 if _is_compatible(which_anyon if which_anyon != 'HCB' else 'HCB', ee, aa, bb, ff, bb, cc, dd) else 0

    if which_anyon == 'Ising':
        if [aa, bb, cc, dd] == [0.5, 0.5, 0.5, 0.5]:
            p = 1.0 / (2 ** 0.5)
            if (ee == 0 and ff == 0) or (ee == 0 and ff == 1) or (ee == 1 and ff == 0):
                return p
            if [ee, ff] == [1, 1]:
                return -p
        if [aa, bb, cc, dd] == [0.5, 1, 0.5, 1] and [ee, ff] == [0.5, 0.5]:
            return -1
        if [aa, bb, cc, dd] == [1, 0.5, 1, 0.5] and [ee, ff] == [0.5, 0.5]:
            return -1
        ok = _is_compatible('Ising', ee, aa, bb, ff, bb, cc, dd)
        return 1 if ok else 0

    if which_anyon == 'Fibonacci':
        p = (1.0 + 5 ** 0.5) / 2.0
        if [aa, bb, cc, dd] == [1, 1, 1, 1]:
            if [ee, ff] == [0, 0]:
                return 1.0 / p
            if (ee == 0 and ff == 1) or (ee == 1 and ff == 0):
                return 1.0 / (p ** 0.5)
            if [ee, ff] == [1, 1]:
                return -1.0 / p
        ok = _is_compatible('Fibonacci', ee, aa, bb, ff, bb, cc, dd)
        return 1 if ok else 0

    raise NotImplementedError(f'F not implemented for {which_anyon}')
