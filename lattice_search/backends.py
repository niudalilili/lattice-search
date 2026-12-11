"""Lattice-reduction backends.

Priority: FLINT (python-flint) > pure Python reference.
python-flint ships abi3 win_amd64 wheels and exposes fmpz_mat.lll, so the fast
path works natively on Windows -- no WSL, no fplll build required.
"""
from . import lll

__all__ = ['reduce_basis', 'available_backends', 'flint_available']


def flint_available():
    """True iff python-flint imports.

    A missing FLINT is a normal, supported state (the pure-Python reference takes
    over). A FLINT that is installed but fails to import is NOT the same thing:
    silently falling back would run every experiment ~100x slower and time out,
    which is indistinguishable from 'the attack failed'. So raise in that case.
    """
    try:
        import flint  # noqa: F401
        return True
    except ImportError:
        return False
    except Exception as exc:
        raise RuntimeError(
            'python-flint is installed but failed to import; refusing to fall back '
            f'to the slow pure-Python backend silently: {exc!r}') from exc


def available_backends():
    out = ['python']
    if flint_available():
        out.insert(0, 'flint')
    return out


def reduce_basis(M, delta=0.99, prefer='auto'):
    """Return the reduced basis as a list of integer rows.

    Rectangular full-row-rank bases (rows < columns) are supported. Dependency
    is detected lazily by the backend; callers that need a classification should
    use :func:`lattice.analyze_basis` first.
    """
    if not M:
        return []
    cols = len(M[0])
    if any(len(row) != cols for row in M):
        raise ValueError('ragged matrix')
    if len(M) > cols:
        raise ValueError(
            f'{len(M)} rows cannot be a row basis in R^{cols}: rows > columns')
    if prefer in ('auto', 'flint') and flint_available():
        from flint import fmpz_mat
        A = fmpz_mat([[int(x) for x in row] for row in M])
        reduced = A.lll(delta=delta)
        # python-flint returns a new matrix instead of mutating in place
        if reduced is not None:
            A = reduced
        return [[int(x) for x in row] for row in A.tolist()]
    if prefer == 'flint':
        raise RuntimeError('python-flint is not installed')
    from fractions import Fraction
    return lll.lll_reduce(M, delta=Fraction(int(delta * 1000), 1000))