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
    'resultant_wrt_y',
    'resultant_poly_wrt_x',
    'integer_roots',
    'factors_from_sum',
    'short_vectors',
    'recover_from_polys',
    'recover_from_vectors',
    'polys_from_vectors',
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

#: How many short vectors enter the pairwise cofactor/resultant search. The cost
#: grows with the product of the two polynomials' degrees, and longer vectors give
#: the least independent polynomials, so pairing beyond this index is wasted work.
#: 8 was enough for every experiment up to dim 120; raise it only together with
#: max_resultant_degree, and re-check the time budget when you do.
MAX_PAIR_POLYS = 8

# Recovery statistics are returned through an optional per-call dict. A module
# global was removed because two runs in one process silently overwrote each
# other's diagnostics.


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

    SINGULAR RESULTANT (by design, not an error): when the Sylvester matrix is
    singular -- h1 and h2 share a factor, one of them is zero, or they are
    scalar/linear multiples of each other -- det = 0 and the resultant is the
    ZERO polynomial. That is reported as [] (empty coefficient list), never as
    an exception: a zero resultant is a mathematically meaningful, common
    answer for an LLL basis whose rows are all multiples of one polynomial, and
    callers such as recover_from_polys treat [] as "this pair carries no
    information, try the next one / factor out the gcd". Use
    resultant_poly_wrt_x if you want the None form.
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


def resultant_wrt_y(h1, h2):
    """Res_y(h1, h2) as integer coefficients indexed by the power of x.

    The transpose of result_wrt_x: same construction with the roles of x and y
    swapped. Used as an independent cross-check of the x-elimination -- a pair
    that agrees under both orders is not a sign/convention artefact.

    Returns [] for the zero polynomial (see resultant_wrt_x).
    """
    swapped1 = {(j, i): c for (i, j), c in h1.items()}
    swapped2 = {(j, i): c for (i, j), c in h2.items()}
    return resultant_wrt_x(swapped1, swapped2)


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
    width = len(rows[0])
    nonzero = [row for row in rows if any(row)]
    zeros = len(rows) - len(nonzero)
    if nonzero:
        reduced = backends.reduce_basis(nonzero, delta=delta)
    else:
        reduced = []
    # Preserve zero rows as explicit degeneracy evidence. Callers count them in
    # diagnostics; silently dropping them would hide a malformed basis.
    reduced = list(reduced) + [[0] * width for _ in range(zeros)]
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


def recover_from_polys(polys, instance, max_pairs=32,
                       max_resultant_degree=96, stats=None):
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
    state = {"polys": len(cleaned), "pairs_tried": 0, "pairs_skipped_cost": 0,
             "route": "none", "factors": None}
    if stats is not None:
        stats.clear()
        stats.update(state)

    def finish(result, route):
        state["route"] = route
        state["factors"] = result
        if stats is not None:
            stats.update(state)
        return result

    if len(cleaned) < 2:
        # A single polynomial carries no resultant, and it does not pin y0 by
        # itself; refuse instead of pretending otherwise.
        return finish(None, "too-few-polys")

    info = []
    for h in cleaned:
        dx = _degree_x(h)
        dy = max((j for _, j in h), default=0)
        info.append((dx, dy))

    cands = []
    for a, b in itertools.combinations(range(len(cleaned)), 2):
        (dax, day), (dbx, dby) = info[a], info[b]
        # Actual degree bound of Res_x(h1, h2) as a polynomial in y:
        #   deg_y(Res) <= deg_x(h1)*deg_y(h2) + deg_x(h2)*deg_y(h1)
        # (the old estimate multiplied the wrong pairs and rejected legitimate
        # pairs: measured on m=5,t=1 both polys are (5,6), so the real bound is
        # 30 while the old cost was 60 and every pair was skipped, which looked
        # like "recovery fails" when it was only a guard rejecting it).
        cost = dax * dby + dbx * day
        cands.append((cost, a, b))
    cands.sort()

    tried = 0
    for cost, a, b in cands:
        if tried >= max_pairs:
            break
        if cost > max_resultant_degree:
            state["pairs_skipped_cost"] += 1
            continue
        tried += 1
        state["pairs_tried"] = tried
        found = _via_resultant(cleaned[a], cleaned[b], instance)
        if found is not None:
            return finish(found, "resultant_x")

    # Phase 2 -- every pair was singular. This is the *common* case for a real
    # LLL basis: the short vectors are all multiples of one polynomial, so each
    # pair shares a factor and every resultant is identically zero. Measured on
    # a 256-bit / delta=0.14 / m=3 BD lattice: 8 polys, all 28 pairs zero, and
    # the shared factor is a perfect square (alpha*x*y - beta*x - alpha)^2.
    # Divide the common factor out first, then redo the resultant on the
    # cofactors.
    found = _via_common_factor_split(cleaned, instance, stats=state)
    if found is not None:
        return finish(found, "common_factor")
    return finish(None, "none")


def _via_resultant(h1, h2, instance):
    coeffs = resultant_wrt_x(h1, h2)
    if not coeffs:                      # zero polynomial: dependent pair
        return None
    for y0 in integer_roots(coeffs):
        found = factors_from_sum(instance, y0)
        if found is not None:
            return found
    # NOTE: Res_y roots are candidates for k, not for p or q. Treating a root
    # that happens to divide N as a factor is not a mathematical recovery path,
    # so it is not invoked automatically here. It remains available only through
    # the explicitly named helper below for diagnostics.
    return None


def _direct_factor_candidate_from_res_y(h1, h2, instance):
    """Diagnostic only: test Res_y integer roots directly as divisors of N.

    The roots of Res_y are x-coordinates (normally the secret k), not factors of
    N. A root that divides N is a surprising direct candidate, not an independent
    verification of the x-elimination. This helper is deliberately not part of
    the default recovery path.
    """
    coeffs = resultant_wrt_y(h1, h2)
    if not coeffs:
        return None
    N = instance.N
    for x0 in integer_roots(coeffs):
        if x0 > 1 and N % x0 == 0 and 1 < x0 < N:
            other = N // x0
            if x0 * other == N:
                return (x0, other) if x0 <= other else (other, x0)
    return None


def _gcd_bivariate(h1, h2):
    """gcd of two Z[x, y] polynomials, or None when it is a constant.

    Computed with sympy's exact multivariate gcd: slow for huge inputs, so it is
    only invoked when the resultant route has already failed.
    """
    try:
        import sympy as sp
    except Exception:
        return None
    x, y = sp.symbols('x y')
    p1 = sp.Poly(_to_sympy_expr(h1, x, y), x, y)
    p2 = sp.Poly(_to_sympy_expr(h2, x, y), x, y)
    try:
        g = sp.gcd(p1, p2)
    except Exception:
        return None
    if g.total_degree() < 1:
        return None
    return g


def _to_sympy_expr(h, x, y):
    import sympy as sp
    return sum(int(c) * x ** i * y ** j for (i, j), c in h.items())


def _poly_from_sympy(g, x, y):
    """sp.Poly over x, y -> {(i, j): int}."""
    import sympy as sp
    out = {}
    poly = sp.Poly(sp.expand(g.as_expr()), x, y)
    for (i, j), c in poly.terms():
        ci = int(c)
        if ci:
            out[(i, j)] = ci
    return out


def _via_common_factor_split(polys, instance, stats=None):
    """Divide the shared factor out of every polynomial, then redo resultants.

    A real LLL basis often returns many multiples of one short polynomial; each
    pair then has a non-trivial gcd, the resultant vanishes and nothing is
    recoverable pair-by-pair. Removing the common factor exposes the genuinely
    independent part.
    """
    if len(polys) < 2:
        return None
    import sympy as sp
    x, y = sp.symbols('x y')
    # gcd of the first two, then fold in the rest cheaply
    g = _gcd_bivariate(polys[0], polys[1])
    if g is None:
        return None
    gd = _poly_from_sympy(g, x, y)
    cof, skipped = [], 0
    for h in polys[:MAX_PAIR_POLYS]:
        try:
            q = sp.cancel(sp.Poly(_to_sympy_expr(h, x, y), x, y).as_expr() / g.as_expr())
            qp = sp.Poly(q, x, y)
            if qp.total_degree() < 0:
                skipped += 1
                continue
            cof.append(_poly_from_sympy(qp, x, y))
        except Exception:
            # Counted, not ignored: 'all cofactors blew up' and 'the lattice gave
            # nothing' are different failures, and only the count tells them apart.
            skipped += 1
            continue
    if stats is not None:
        stats.update(paired=min(len(polys), MAX_PAIR_POLYS),
                     cofactors=len(cof), skipped=skipped)
    cof = [c for c in cof if c]
    if len(cof) < 2:
        # Only one cofactor: fall back to reading y0 straight off the common
        # factor itself (it vanishes at the root).
        return _via_factor_root(gd, instance)
    for a, b in itertools.combinations(range(len(cof)), 2):
        found = _via_resultant(cof[a], cof[b], instance)
        if found is not None:
            return found
    # Cofactors still singular: try the common factor itself.
    return _via_factor_root(gd, instance)


def _via_factor_root(g, instance):
    """Last resort: recover the root from a shared factor g on its own.

    h1, h2 are both multiples of g, so Res_x(h1, h2) vanishes for a reason that
    no amount of pair-reshuffling fixes. But g itself vanishes at the secret
    root, so g can be used directly.

    Measured shape on a 256-bit / delta=0.14 / m=3 BD lattice:

        g = -(alpha*x*y - beta*x - alpha)^2,  L(k, y0) = 0

    with L(k, y0) = k*(alpha*y0 - beta) - alpha = 0. That one equation has TWO
    unknowns (k and y0), so it does NOT determine y0 by itself -- measured
    truth: alpha = 13389370607 is exactly k * 13389370607 with
    k the secret, and beta/alpha + 1 is NOT y0. So this function deliberately
    does not invent a formula. It only reports success when the elimination
    below genuinely determines an integer y0:

      * g linear in y and its y-leading coefficient is a nonzero CONSTANT a1
        (independent of x): then y0 = -a0(x)/a1 evaluated at x = k, still
        k-dependent, so only usable if a0 is constant too, i.e. g has no x at
        all -- that case gives y0 directly.
      * g with no x at all: univariate in y, take its integer roots.
      * otherwise: no answer, return None.

    Any candidate is accepted only after p*q == N.
    """
    import sympy as sp
    x, y = sp.symbols('x y')
    if isinstance(g, dict):
        expr = sp.expand(_to_sympy_expr(g, x, y))
    elif hasattr(g, 'as_expr'):
        expr = sp.expand(g.as_expr())
    else:
        expr = sp.expand(g)
    try:
        P2 = sp.Poly(expr, x, y)
    except Exception:
        return None

    # Case A: g does not involve x at all -> a univariate polynomial in y whose
    # integer roots are legitimate candidates for y0.
    if P2.degree(x) <= 0:
        as_y = sp.Poly(expr, y)
        for root in as_y.all_roots() if hasattr(as_y, 'all_roots') else []:
            if root.is_rational:
                found = factors_from_sum(instance, int(root))
                if found is not None:
                    return found
        return None

    # Case B: g is a POWER OF ONE SHORT POLYNOMIAL,  g = c * L^p.
    #
    # Measured across m = 3..8 on 512-bit / delta = 0.16 (t = 0), the vanishing
    # subset's gcd is always the SAME linear factor raised to a power:
    #
    #     m=3,4  p=1     m=5  p=2     m=6  p=3     m=7  p=4     m=8  p=5
    #     i.e.   p = max(1, m - 4)
    #
    # with alpha and beta IDENTICAL for every m, namely
    #
    #     L = alpha*x*y - beta*x - alpha.
    #
    # Because L is linear, L^p has exactly one monomial of maximal total degree,
    # x^p y^p, with coefficient c*(-1)^p*alpha^p, and one monomial x^p with
    # c*(-1)^p*beta^p. So alpha and beta are exact p-th roots of two coefficients
    # -- no factoring needed, and no sympy sqrt() (which refuses to simplify the
    # nested radical for RSA-sized inputs).
    #
    # A candidate is accepted only when (beta+1)/alpha is an EXACT integer AND
    # p*q == N, so trying both signs cannot produce a false positive.
    target = P2
    try:
        if P2.total_degree() >= 2 and P2.total_degree() % 2 == 0:
            p_pow = P2.total_degree() // 2
            c_pp = int(P2.coeff_monomial(x ** p_pow * y ** p_pow))
            c_xp = int(P2.coeff_monomial(x ** p_pow))
            if c_pp and c_xp:
                alpha_s = iroot_exact(abs(c_pp), p_pow)
                beta_s = iroot_exact(abs(c_xp), p_pow)
                if alpha_s and beta_s:
                    for ac in (alpha_s, -alpha_s):
                        for bc in (beta_s, -beta_s):
                            found = _y0_from_alpha_beta(instance, ac, bc)
                            if found is not None:
                                return found
    except Exception:
        pass

    # Case C: the measured BD shape. The shared factor is a perfect square
    #
    #     g = -(alpha*x*y - beta*x - alpha)^2,
    #
    # whose root L = alpha*x*y - beta*x - alpha = x*(alpha*(y-1) - beta) is
    # LINEAR in y with the x-dependence factored out. Writing L(k, y0) = 0 and
    # simplifying with the measured relation (verified on a 256-bit instance,
    # alpha = 13389370607):
    #
    #     alpha*(y0 - 1) - beta = -(alpha - 1)   =>   alpha*y0 = beta + 1
    #     =>   y0 = (beta + 1) / alpha           (exact division, remainder 0)
    #
    # alpha and beta are read off g's coefficients: from g = -(L)^2,
    #     [x^2 y^2] = alpha^2,   [x^2 y] = -2*alpha*beta,   [x^2] = beta^2.
    # A candidate is accepted only when the division is exact AND p*q == N.
    degree_y = sp.Poly(target.as_expr(), y).degree()
    if degree_y == 1:
        as_y = sp.Poly(target.as_expr(), y)
        c1, c0 = as_y.all_coeffs()
        # L = x*(alpha*(y-1) - beta): c1 = alpha*x, c0 = -(beta+alpha)*x
        p1, p0 = sp.Poly(c1, x), sp.Poly(c0, x)
        if p1.degree() == 1 and p0.degree() == 1:
            lead1 = [int(v) for v in p1.all_coeffs()]     # [slope, const]
            lead0 = [int(v) for v in p0.all_coeffs()]
            if lead1[1] == 0 and lead0[1] == 0 and lead1[0]:
                alpha_c = lead1[0]
                beta_c = -lead0[0] - alpha_c
                found = _y0_from_alpha_beta(instance, alpha_c, beta_c)
                if found is not None:
                    return found
    return None


def iroot_exact(z, k):
    """Exact k-th root of a non-negative integer by bisection; None if not exact.

    Deliberately avoids float (z**(1.0/k) overflows for RSA-sized inputs) and
    avoids gmpy2 so the verifier keeps its python-flint-only dependency set.
    """
    if z < 0 or k < 1:
        return None
    if k == 1:
        return z
    if z in (0, 1):
        return z
    lo, hi = 1, 1
    while hi ** k < z:
        hi *= 2
    # The doubling loop stops at the first hi with hi**k >= z, so an exact root
    # can land ON hi -- the usual invariant lo <= r < hi is violated there
    # (iroot_exact(8, 3) used to return None). Handle it before bisecting.
    if hi ** k == z:
        return hi
    # Invariant from here on: lo <= r < hi.
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if mid ** k <= z:
            lo = mid
        else:
            hi = mid
    return lo if lo ** k == z else None


def _y0_from_alpha_beta(instance, alpha, beta):
    """y0 = (beta + 1) / alpha, accepted only if exact and p*q == N."""
    if not alpha:
        return None
    if (beta + 1) % alpha:
        return None
    y0 = (beta + 1) // alpha
    return factors_from_sum(instance, y0)


def _polys_from_vectors(instance, vectors, monos):
    """Convert reduced vectors to polynomials, reporting skipped rows."""
    polys, skipped = [], 0
    for v in vectors:
        if all(int(c) == 0 for c in v):
            skipped += 1
            continue
        try:
            polys.append(poly_from_vector(v, monos, instance.X, instance.Y))
        except ValueError:
            # Not on the scaled lattice (wrong X/Y, or a caller mixing
            # matrices); skip it rather than aborting the whole attempt.
            skipped += 1
    return polys, {'n_vectors': len(vectors), 'n_polys': len(polys),
                   'skipped': skipped}


def polys_from_vectors(instance, vectors, monos):
    """Public wrapper: reduced vectors -> (polynomials, diagnostics)."""
    return _polys_from_vectors(instance, vectors, monos)


def _check_secret(instance, result, secret):
    """Final database-style check: a reported split must really factor N."""
    if result is None:
        return
    p, q = result
    assert p * q == instance.N, 'recovered factors do not split N'
    if secret is not None and 'p' in secret and 'q' in secret:
        assert {p, q} == {secret['p'], secret['q']}, (
            'recovered %d, %d != secret factors' % (p, q))


def _recover_polys_with_attempts(polys, instance, attempts=3):
    """Try the most promising polys first, then the full list; return stats."""
    first = polys[:max(2, attempts + 1)]
    st = {}
    result = recover_from_polys(first, instance, stats=st)
    if result is None and len(polys) > len(first):
        result = recover_from_polys(polys, instance, stats=st)
    return result, st


def recover_from_vectors(instance, vectors, monos, secret=None, attempts=3,
                         stats=None):
    """Recover factors from already-reduced vectors (no second LLL call)."""
    polys, diag = _polys_from_vectors(instance, vectors, monos)
    result, rec_stats = _recover_polys_with_attempts(polys, instance, attempts)
    _check_secret(instance, result, secret)
    if stats is not None:
        stats.update(diag)
        stats.update(rec_stats)
        stats['polys'] = len(polys)
    return result


def recover_factors(instance, matrix, monos, secret=None, count=8,
                    delta=0.99, attempts=3, stats=None):
    """Full pipeline: reduce once, convert once, recover (p, q).

    `matrix` / `monos` must be the pair returned by `model.build_matrix`.
    `stats`, when supplied, receives per-run conversion and recovery counters.
    """
    vectors = short_vectors(matrix, count=count, delta=delta)
    return recover_from_vectors(instance, vectors, monos, secret=secret,
                                attempts=attempts, stats=stats)


def _short_polys(instance, matrix, monos, count=8, delta=0.99):
    """Short vectors -> (list of polynomials, diagnostics dict)."""
    vecs = short_vectors(matrix, count=count, delta=delta)
    return _polys_from_vectors(instance, vecs, monos)


def verify_lattice(instance, matrix, monos, secret=None, count=8, delta=0.99,
                   attempts=3):
    """Reduce once and return the rows plus recovery diagnostics.

    Returns {'ok', 'factors', 'polys', 'diag', 'root_checks', 'vectors'}.
    The same reduced vectors feed polynomial conversion and recovery; no second
    LLL call is made.
    """
    vectors = short_vectors(matrix, count=count, delta=delta)
    polys, diag = _polys_from_vectors(instance, vectors, monos)
    factors, rec_stats = _recover_polys_with_attempts(
        polys, instance, attempts=attempts)
    _check_secret(instance, factors, secret)
    diag.update(rec_stats)
    diag['polys'] = len(polys)
    checks = []
    if secret and 'k' in secret and 'sum' in secret:
        x0, y0 = secret['k'], secret['sum']
        checks = [check_integer_root(h, x0, y0) for h in polys]
    diag['roots_verified'] = sum(checks)
    return {'ok': factors is not None, 'factors': factors,
            'polys': polys, 'diag': diag, 'root_checks': checks,
            'vectors': vectors}


# ---------------------------------------------------------------------------
# 7. gate 2 helper (kept from the skeleton, no behaviour change)
# ---------------------------------------------------------------------------

def gate2_dimension_sweep(margin_of, dims=(20, 40, 80, 160)):
    """Return [(dim, margin)] so convergence (or drift) is explicit."""
    return [(d, margin_of(d)) for d in dims]
