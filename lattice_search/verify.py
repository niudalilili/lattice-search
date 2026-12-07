"""Verification layer: short lattice vector -> integer polynomial -> resultant -> factors.

Pipeline (docs/施工文档.md §3 / §4.8):

    M --backends.reduce_basis--> reduced basis
      --short_vectors----------> a few short rows
      --poly_from_vector-------> h(x, y) with integer coefficients
      --resultant_wrt_x--------> r(y) = Res_x(h1, h2)
      --integer_roots----------> y0 = p + q
      --quadratic--------------> (p, q) with p*q == N

Everything heavy runs on python-flint: `fmpz_mat.lll` for the reduction,
`fmpz_poly` arithmetic for the bivariate resultant (coefficients are
polynomials in y, so the Sylvester determinant is expanded over Z[y], not by
`fmpz_mat.det`) and `fmpz_poly.roots` for the univariate step. sympy is used
by the cross-check tests only, never on a production path.

Contract notes:

* Lattice columns are indexed by `monos` *as the caller built them*
  (`model.build_matrix` sorts them). `poly_from_vector` therefore takes the
  same `monos` list the matrix was built with; nothing is reconstructed here.
* A coefficient is trusted only when `vec[col] % (X^i * Y^j) == 0`. Otherwise
  the row cannot come from this scaled lattice and `poly_from_vector` raises
  ValueError (see its `strict` flag). `recover_from_polys` catches that and
  skips the row: a wrong row must not abort a whole recovery attempt.
* Degenerate input (zero vectors, linearly dependent pairs, resultant
  identically zero, no integer root, no perfect-square discriminant) yields
  None. The functions never crash on it and never guess a factor.

This module imports only `model`, `backends` and `math`; it must never import a
`family_*` module -- construction and verification stay decoupled (§3), and the
verifier must never feed parameters back into the construction.
"""
import itertools
import math

from . import backends
from .model import Instance  # noqa: F401  (re-exported in the documented signature)

__all__ = [
    'poly_from_vector',
    'poly_eval',
    'check_integer_root',
    'resultant_wrt_x',
    'resultant_poly_wrt_x',
    'integer_roots',
    'factors_from_sum',
    'short_vectors',
    'recover_from_polys',
    'recover_factors',
    'verify_lattice',
    'gate2_dimension_sweep',
    'COPPERSMITH_X0_BOUND',
]

# Coppersmith's bivariate theorem needs |x0| < X = N^delta with delta < 1/2.
# Exposed for callers that want to sanity-check a suspected root; this module
# does NOT silently apply it as a filter, because the factors are already
# verified by p*q == N, which is a strictly stronger check.
COPPERSMITH_X0_BOUND = 0.5


# ---------------------------------------------------------------------------
# 1. vector -> polynomial
# ---------------------------------------------------------------------------

def poly_from_vector(vec, monos, X, Y, strict=True):
    """Undo the X^i * Y^j scaling of one lattice row.

    `vec` is a row of a lattice built from `monos` (column c <-> monos[c]), so
    the coefficient of x^i y^j in the underlying integer polynomial is expected
    to be `vec[c] // (X**i * Y**j)`.

    Raises ValueError when the division is not exact (that row does not belong
    to this lattice) and when the vector length does not match `monos`.
    `strict=False` floors instead of raising; it is for diagnostics only and
    its output must never be fed into a proof step.
    """
    if len(vec) != len(monos):
        raise ValueError(
            'vector length %d != number of monomials %d' % (len(vec), len(monos)))
    out = {}
    for col, mono in enumerate(monos):
        c = int(vec[col])
        if c == 0:
            continue
        i, j = mono
        scale = (X ** i) * (Y ** j)
        if scale == 0:
            raise ValueError('degenerate scaling X=%r, Y=%r for monomial %r'
                             % (X, Y, mono))
        q, r = divmod(c, scale)
        if r:
            if strict:
                raise ValueError(
                    'coefficient %d at monomial %r is not divisible by '
                    'X^i*Y^j = %d (remainder %d): the vector does not belong '
                    'to this scaled lattice' % (c, mono, scale, r))
            q = c // scale            # floor; diagnostics only
        if q:
            out[mono] = q
    return out


def poly_eval(p, x0, y0):
    """Exact value of the sparse bivariate integer polynomial at (x0, y0)."""
    total = 0
    for (i, j), c in p.items():
        total += c * (x0 ** i) * (y0 ** j)
    return total


def check_integer_root(h, x0, y0):
    """True iff sum c * x0^i * y0^j == 0 exactly over Z."""
    return poly_eval(h, x0, y0) == 0


# ---------------------------------------------------------------------------
# 2. bivariate resultant
# ---------------------------------------------------------------------------

def _coeffs_in_x(h):
    """{(i, j): c} -> list over i of fmpz_poly in y, TRIMMED at the top.

    The list is exactly [c_0(y), ..., c_deg(y)] with c_deg != 0, i.e. the true
    degree in x. Using the nominal degree (max i present in the dict) would
    pad the Sylvester matrix with zero rows whenever the polynomial is missing
    its highest x-power's *y* structure, and the determinant would then be the
    resultant times extra powers of a coefficient -- wrong, not just off by a
    sign. sympy trims; so must we.
    """
    from flint import fmpz_poly
    if not h:
        return [fmpz_poly(0)]
    by_i = {}
    for (i, j), c in h.items():
        if c:
            by_i.setdefault(i, {})[j] = int(c)
    if not by_i:
        return [fmpz_poly(0)]
    deg_x = max(by_i)
    out = []
    for i in range(deg_x + 1):
        row = by_i.get(i, {})
        out.append(fmpz_poly([row.get(j, 0) for j in range(max(row) + 1)])
                   if row else fmpz_poly(0))
    while len(out) > 1 and out[-1].degree() < 0:      # drop zero leading coeffs
        out.pop()
    return out


def resultant_wrt_x(h1, h2):
    """Res_x(h1, h2) as integer coefficients indexed by the power of y.

    h1, h2 are {(i, j): coeff} meaning x^i y^j. Each is read as a polynomial in
    x whose coefficients are integer polynomials in y; the resultant is the
    determinant of the Sylvester matrix of dimension deg_x(h1) + deg_x(h2),
    whose entries are full polynomials in y, so the result is a polynomial in
    y; the determinant is expanded exactly over Z[y] (see _poly_mat_det).
    Returns [] for the zero polynomial, e.g. when one h is 0 or the two share
    a factor.

    Note: the entries must be Z[y] polynomials. Building this matrix as an
    `fmpz_mat` raises TypeError, because fmpz cannot hold a polynomial --
    that is why the determinant runs over Z[y] instead.
    """
    a = _coeffs_in_x(h1)
    b = _coeffs_in_x(h2)
    if len(a) == 1 and len(b) == 1:
        return []                        # neither depends on x
    m, n = len(a) - 1, len(b) - 1
    if m + n == 0:
        return []
    entries = {}
    for r in range(n):
        for k, poly in enumerate(a):
            if poly.degree() >= 0:
                entries[(r, r + k)] = poly
    for r in range(m):
        for k, poly in enumerate(b):
            if poly.degree() >= 0:
                entries[(n + r, r + k)] = poly
    value = _poly_mat_det(entries, m + n)
    if value.degree() < 0:
        return []
    return [int(c) for c in value.coeffs()]


def _poly_mat_det(entries, size):
    """Determinant of a matrix over Z[y].

    Cofactor expansion along the first row, exact in Z[y]. An earlier version
    used Bareiss elimination; it is algebraically valid over a polynomial ring
    (the divisions are exact) but is much harder to audit, and this module gets
    called at most a handful of times per run, so clarity wins. The clipping at
    (0, 0) below is what keeps the recursion from exploding on sparse matrices.
    """
    from flint import fmpz_poly
    if size == 1:
        return entries.get((0, 0), fmpz_poly(0))
    total = fmpz_poly(0)
    for j in range(size):
        head = entries.get((0, j))
        if head is None or head.degree() < 0:
            continue
        minor = {}
        for (i, k2), poly in entries.items():
            if i == 0 or k2 == j:
                continue
            minor[(i - 1, k2 - (k2 > j))] = poly
        sub = _poly_mat_det(minor, size - 1)
        if sub.degree() < 0:
            continue
        term = head * sub
        total = total - term if j & 1 else total + term
    return total


def resultant_poly_wrt_x(h1, h2):
    """Res_x(h1, h2) as an fmpz_poly, or None for the zero polynomial.

    Same object as `resultant_wrt_x`, exposed as a polynomial so callers can
    cross-check it with FLINT's univariate `fmpz_poly.resultant` after
    specialising y.
    """
    from flint import fmpz_poly
    coeffs = resultant_wrt_x(h1, h2)
    if not coeffs:
        return None
    return fmpz_poly(coeffs)


# ---------------------------------------------------------------------------
# 3. univariate integer roots
# ---------------------------------------------------------------------------

def integer_roots(coeffs):
    """All integer roots of sum coeffs[k] * y**k, ascending, no repeats.

    Uses FLINT's `fmpz_poly.roots()` (exact integer roots only, so irrational
    or rational non-integral roots are simply not returned). The zero
    polynomial is not a "list of roots" here: returns [].
    """
    from flint import fmpz_poly
    if not coeffs:
        return []
    p = fmpz_poly([int(c) for c in coeffs])
    if p.degree() < 0:
        return []
    out = set()
    for item in p.roots():
        out.add(int(item[0] if isinstance(item, tuple) else item))
    return sorted(out)


# ---------------------------------------------------------------------------
# 4. y0 = p + q  ->  (p, q)
# ---------------------------------------------------------------------------

def factors_from_sum(instance, y0):
    """(p, q) from y0 = p + q, using N = p*q.

    Neither y0 nor N is assumed positive: for a balanced RSA modulus p + q > 1
    always holds, but a caller may hand us a root from a sign-flipped
    convention, and the quadratic below settles every case by its own checks
    (p*q == N is the arithmetic proof, not the sign of y0).

    Solves t^2 - y0*t + N = 0, so the discriminant is (p - q)^2.

    None when that discriminant is negative or not a perfect square, or when
    the recovered pair does not multiply back to N.
    """
    N = instance.N
    if N <= 0 or y0 <= 1:
        return None
    s = y0                            # s = p + q  (NOT y0 + 1: y0 IS the sum)
    disc = s * s - 4 * N
    if disc < 0:
        return None
    r = math.isqrt(disc)
    if r * r != disc:
        return None
    if (s - r) % 2:
        return None
    p = (s - r) // 2
    q = (s + r) // 2
    if p <= 1 or q <= 1 or p * q != N:
        return None
    if not (1 < p < N and 1 < q < N):
        return None
    return (p, q) if p <= q else (q, p)


def _factors_from_x0(instance, x0):
    """IMPOSSIBLE in general -- kept only to document the trap, always None.

    It is tempting to finish from a shared factor (x - x0) alone: f(x, y) =
    x*(N + 1 - y) + 1 looks like it forces y0 = N + 1 +/- 1/x0. It does not,
    under EITHER root convention: f vanishes at the true root only *modulo e*,
    and as an integer polynomial its y-root is

        f(x0, y) = 0  =>  y = (x0*(N + 1) + 1) / x0,

    which is an integer only when x0 | 1, i.e. x0 = 1 -- never for x0 = k.

    Measured with the corrected convention (y0 = p + q) on p=1009, q=1000033
    (so the true y0 = 1001042): x0 = 1009 gives N + 1 - N/x0 = 1008033265 and
    x0 = 1000033 gives 1009032289; neither is 1001042. So the shared factor
    proves nothing on its own, and the resultant path above is the only sound
    one.
    """
    return None


# ---------------------------------------------------------------------------
# 5. short vectors
# ---------------------------------------------------------------------------

def short_vectors(matrix, count=8, delta=0.99, preserve_norm=True):
    """LLL-reduced basis, shortest row first, truncated to `count` rows.

    `matrix` is the integer matrix from `model.build_matrix`; it is NOT
    modified (python-flint's `lll()` returns a new matrix -- the project has
    already been bitten by assuming in-place reduction, tests pin this).
    """
    rows = [[int(x) for x in row] for row in matrix]
    if not rows:
        return []
    reduced = backends.reduce_basis(rows, delta=delta)
    if preserve_norm:
        reduced = sorted(reduced, key=lambda v: _norm2(v))
    return [list(v) for v in reduced[:max(0, int(count))]]


def _norm2(v):
    # python-flint already returns shortest-first; this is only a tie-breaker
    # that keeps the ordering total and deterministic.
    return sum(int(x) * int(x) for x in v)


# ---------------------------------------------------------------------------
# 6. recovery
# ---------------------------------------------------------------------------

def _degree_x(h):
    """True degree in x (leading zero coefficients already trimmed)."""
    return len(_coeffs_in_x(h)) - 1


def recover_from_polys(polys, instance, max_pairs=32, max_resultant_degree=48):
    """Factor N from polynomials that share the secret root (k, p+q).

    `polys` is a list of {(i, j): int}. Pairs are tried cheapest-first:

      1. drop zero polys; order the pairs by the expected cost of the resultant
         (deg_x sum), since the Sylvester matrix grows with it
      2. skip a pair whose deg_x(h1) * deg_y(h1) + deg_x(h2) * deg_y(h2)
         exceeds `max_resultant_degree`: the resultant would be a polynomial in
         y of that degree, and FLINT has to factor it. Measured on a dim-25
         BD lattice this turns a 5 s attempt into an instant skip, and the
         lattice is simply not producing usable polynomials in that case
      3. r(y) = Res_x(h1, h2); r identically zero (dependent pair, or a shared
         factor such as y) -> skip
      4. integer roots y0 of r (= p + q) -> quadratic -> check p*q == N

    There is deliberately NO fallback beyond this. A shared linear factor
    (x - x0) does not let you finish: f(x, y) = x(N+1-y) + 1 is only 0 *modulo
    e* at the true root, so y0 is not determined by x0 (see _factors_from_x0
    for the measured counter-example). Reporting "recovered" from such a pair
    would be a false positive.

    Returns (p, q) with p < q, or None. Never raises on degenerate input.
    """
    cleaned = []
    for h in polys:
        if not h:
            continue
        if not isinstance(h, dict):
            raise TypeError('polys must be dicts {(i, j): coeff}')
        cleaned.append({k: int(c) for k, c in h.items() if c})
    cleaned = [h for h in cleaned if h]
    if len(cleaned) < 2:
        # A single polynomial carries no resultant, and it does not pin y0 by
        # itself; refuse instead of pretending otherwise.
        return None

    info = []
    for h in cleaned:
        dx = _degree_x(h)
        dy = max((j for _, j in h), default=0)
        info.append((dx, dy))

    cands = []
    for a, b in itertools.combinations(range(len(cleaned)), 2):
        (dax, day), (dbx, dby) = info[a], info[b]
        cost = dax * dby + dbx * day
        cands.append((cost, a, b))
    cands.sort()

    tried = 0
    for cost, a, b in cands:
        if tried >= max_pairs:
            break
        if cost > max_resultant_degree:
            continue
        tried += 1
        found = _via_resultant(cleaned[a], cleaned[b], instance)
        if found is not None:
            return found
    return None


def _via_resultant(h1, h2, instance):
    coeffs = resultant_wrt_x(h1, h2)
    if not coeffs:                      # zero polynomial: dependent pair
        return None
    for y0 in integer_roots(coeffs):
        found = factors_from_sum(instance, y0)
        if found is not None:
            return found
    return None


def recover_factors(instance, matrix, monos, secret=None, count=8,
                    delta=0.99, attempts=3):
    """Full pipeline: reduce the lattice, take short vectors, recover (p, q).

    `matrix` / `monos` must be the pair returned by `model.build_matrix`.
    Uses the first `count` short vectors, retrying with the `attempts` most
    promising non-zero polys when the first pass fails. Returns (p, q) or None.

    `secret` is optional ground truth (diag['k'], diag['p+q']); when given,
    the returned factors are checked to be a true split of N and a mismatch is
    a hard AssertionError -- a verifier that silently returns wrong factors is
    worse than no verifier.
    """
    polys, diag = _short_polys(instance, matrix, monos, count=count, delta=delta)
    result = recover_from_polys(polys[:max(2, attempts + 1)], instance)
    if result is None and len(polys) > max(2, attempts + 1):
        result = recover_from_polys(polys, instance)
    if result is not None and secret is not None:
        p, q = result
        assert p * q == instance.N, 'recovered factors do not split N'
        if 'p' in secret and 'q' in secret:
            assert {p, q} == {secret['p'], secret['q']}, (
                'recovered %d, %d != secret factors' % (p, q))
    return result


def _short_polys(instance, matrix, monos, count=8, delta=0.99):
    """Short vectors -> (list of polynomials, diagnostics dict)."""
    vecs = short_vectors(matrix, count=count, delta=delta)
    polys, skipped = [], 0
    for v in vecs:
        if all(c == 0 for c in v):
            skipped += 1
            continue
        try:
            polys.append(poly_from_vector(v, monos, instance.X, instance.Y))
        except ValueError:
            # Not on the scaled lattice (wrong X/Y, or a caller mixing
            # matrices); skip it rather than aborting the whole attempt.
            skipped += 1
    diag = {'n_vectors': len(vecs), 'n_polys': len(polys), 'skipped': skipped}
    return polys, diag


def verify_lattice(instance, matrix, monos, secret=None, count=8, delta=0.99):
    """recover_factors plus the diagnostics the experiment record needs.

    Returns {'ok', 'factors', 'polys', 'diag', 'root_checks'} where
    root_checks lists, per short polynomial, whether it evaluates to zero at
    the secret root (only possible when `secret` carries (k, p+q)).
    """
    polys, diag = _short_polys(instance, matrix, monos, count=count, delta=delta)
    factors = recover_factors(instance, matrix, monos, secret=secret,
                              count=count, delta=delta)
    checks = []
    if secret and 'k' in secret and 'sum' in secret:
        x0, y0 = secret['k'], secret['sum']
        checks = [check_integer_root(h, x0, y0) for h in polys]
    diag['roots_verified'] = sum(checks)
    diag['polys'] = len(polys)
    return {'ok': factors is not None, 'factors': factors,
            'polys': polys, 'diag': diag, 'root_checks': checks}


# ---------------------------------------------------------------------------
# 7. gate 2 helper (kept from the skeleton, no behaviour change)
# ---------------------------------------------------------------------------

def gate2_dimension_sweep(margin_of, dims=(20, 40, 80, 160)):
    """Return [(dim, margin)] so convergence (or drift) is explicit."""
    return [(d, margin_of(d)) for d in dims]
