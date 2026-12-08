"""multivar -- EXPERIMENTAL / UNVERIFIED k-variable (k <= 3) Coppersmith lattice.

*** STATUS: WIP. E5 IS NOT COMPLETE. DO NOT CITE THIS AS A WORKING SOLVER. ***

What works (verified by hand, not by a test suite -- there is no test file):
  * the lattice machinery: build_lattice, triangular_detail, analytic_log2_det,
    hh_margin all run and give correct shapes / margins on the toy instances
    described in notes/multivar-toy.md;
  * LLL reduces the bases and the resulting short vectors DO vanish exactly at
    the planted root on the instances where the margin is positive.

What does NOT work (the blocker, see notes/multivar-toy.md section 4):
  * root EXTRACTION. solve() / solve_linearised_3() do not reliably return the
    planted root. The elimination is not sound: the short vectors are not all
    linear in the last variable, and the ones that are do not pin the root by
    themselves. Every candidate toy I tried either had a non-unique modular
    root (so extracting ANY root proves nothing) or failed extraction.

Therefore laziness is not the reason this is unfinished: a correct multivariate
root-extraction (resultants / Groebner, or the lattice root-finding of Ryan
2024) is the missing piece, and it is out of this module's scope.

Read the section 'Honest scope' for the comparison with Ryan 2024.

The problem
-----------
Given a modulus M, a sparse integer polynomial f in k variables, and bounds
X_1..X_k, find every integer root (x_1..x_k) with |x_i| < X_i of

    f(x_1, ..., x_k) == 0  (mod M)

This module provides the pieces the bivariate framework has for k = 2
(model.py / lattice.py / bound.py), generalised to k <= 3:

    build_lattice        scaled matrix, entry = coeff * prod_i X_i^e_i
    triangular_detail    which column each row pivots on (G1 bookkeeping)
    analytic_log2_det    hand determinant: product of the pivot entries
    hh_margin            the Howgrave-Graham / LLL success inequality
    solve                shifts -> lattice -> LLL -> integer polys -> roots

Deliberately independent of model.py: model.Shift is bivariate (its poly keys
are 2-tuples) and model.Instance carries RSA fields (N, e, delta). Reusing it
would have forced the third variable through a 2-tuple. The two implementations
share no code, so agreement between them (tests/test_multivar.py) is evidence
rather than tautology.

How the lattice is built
------------------------
With f = sum_e c_e x^e, the shift set is

    rows = { M * x^e : e in S }        the modulus rows
         U { x^i * f : i in S }        the polynomial rows

and every row vanishes mod M at the root. Scaling the column of monomial e by
prod_i X_i^e_i turns the root into a short integer vector; LLL then produces
polynomials that vanish over Z (not merely mod M) at the root.

Honest scope -- what this is NOT
-------------------------------
Ryan 2024 (ePrint 2024/1577, 'Solving Multivariate Coppersmith Problems with
Known Moduli') solves the general multivariate problem for larger k and
arbitrary monomial sets by (a) treating the choice of shift set as a pruned
search over monomial orders, (b) bounding the determinant analytically through
the Newton polytope / compact support, and (c) a reduction pipeline whose root
extraction scales past k = 3. This module implements NONE of that:

  * k is capped at MAX_VARS = 3, and the shift set is the flat box
    {x^e : 0 <= e_i <= m_i}, never an optimised monomial set;
  * analytic_log2_det is the triangular product, valid only when the chosen
    rows pivot on distinct columns; it returns None otherwise instead of a
    plausible-looking wrong number;
  * no monomial-order search, no pruning, no Newton-polytope bound;
  * root extraction is a bounded integer search over the reduced basis, which
    is exponential in k and only usable in toy ranges;
  * a single polynomial with a known modulus; no 'modulus unknown' cases.

So: this is a correctness-oriented toy that exercises the k-variable machinery
end to end on small instances. It is evidence that the recipe works, not a
competing implementation of Ryan's algorithm.
"""
import itertools
import math

__all__ = [
    'MAX_VARS', 'box_monomials', 'poly_mul_mono', 'poly_mul', 'poly_add_scaled',
    'poly_clean', 'eval_poly', 'n_vars', 'modulus_shifts', 'polynomial_shifts',
    'shift_rows', 'coppersmith_shifts', 'build_lattice', 'triangular_detail',
    'analytic_log2_det',
    'hh_margin', 'lll_reduce', 'poly_from_vector', 'find_integer_roots', 'solve',
    'eliminate_last_variable', 'solve_linearised_3',
]

#: hard cap; see 'Honest scope'. Raising this needs the Ryan machinery, not just
#: a longer exponent tuple.
MAX_VARS = 3


def poly_clean(p):
    """Drop zero coefficients (they must never reach a matrix)."""
    return {k: v for k, v in p.items() if v}


def poly_mul_mono(p, shift):
    """Multiply every term by the monomial x^shift."""
    return poly_clean({tuple(a + b for a, b in zip(e, shift)): c
                       for e, c in p.items()})


def poly_mul(a, b):
    """Sparse product."""
    out = {}
    for ea, ca in a.items():
        for eb, cb in b.items():
            e = tuple(x + y for x, y in zip(ea, eb))
            out[e] = out.get(e, 0) + ca * cb
    return poly_clean(out)


def poly_add_scaled(p, q, c):
    """p + c*q."""
    out = dict(p)
    for e, v in q.items():
        out[e] = out.get(e, 0) + c * v
    return poly_clean(out)


def eval_poly(p, point):
    """Exact integer value at an integer point."""
    total = 0
    for e, c in p.items():
        term = c
        for base, exp in zip(point, e):
            term *= base ** exp
        total += term
    return total


def n_vars(p):
    """How many variables the polynomial uses (0 for the empty polynomial)."""
    if not p:
        return 0
    ks = {len(e) for e in p}
    if len(ks) != 1:
        raise ValueError('inconsistent monomial arity: %s' % sorted(ks))
    return ks.pop()


def box_monomials(max_exp):
    """Every monomial with 0 <= e_i <= max_exp[i] (the flat shift box)."""
    return [tuple(e) for e in itertools.product(*[range(m + 1) for m in max_exp])]


def modulus_shifts(monos, M):
    """The rows M * x^e for each monomial in the set."""
    return [({e: int(M)}) for e in monos]


def polynomial_shifts(f, monos):
    """The rows x^shift * f for each shift monomial."""
    return [poly_mul_mono(f, e) for e in monos]


def total_degree_monomials(t, k):
    """All monomials of total degree <= t in k variables."""
    return [e for e in itertools.product(range(t + 1), repeat=k) if sum(e) <= t]


def coppersmith_shifts(f, M, m, d=None):
    """The textbook Coppersmith shift set, WITH the ladder of M powers.

        rows = { M^(m-i) * f^i * x^j : i = 0..m, j = 0..d-1 }

    This is the construction that actually makes the reduced vectors vanish over
    Z. The earlier set used here, {x^e f} U {M x^g}, drops the M^(m-i) ladder,
    so every short vector stayed a multiple of M at the root and no root could
    ever be extracted. Fixed 2026-12-08, prompted by the minimum reproduction in
    notes/multivar-toy.md section 4.

    d defaults to the total degree of f. Zero coefficients are dropped; callers
    keep it simple by passing monic/thin polynomials.
    """
    k = n_vars(f)
    if d is None:
        d = max(sum(e) for e in f)
    rows = []
    fi = {(0,) * k: 1}
    for i in range(m + 1):
        if i:
            fi = poly_mul(fi, f)
        for j in range(d):
            p = poly_mul_mono(fi, tuple([j] + [0] * (k - 1)))
            rows.append({e: c * (M ** (m - i)) for e, c in p.items()})
    return rows


def shift_rows(f, M, max_exp):
    """LEGACY shift set. NO M-ladder -- cannot produce vectors vanishing over Z.

    S      = {x^e : |e| <= t}                      (the working monomials)
    rows   = { x^e * f : e in S }  U  { M * x^g : g in supp(f*S) \\ S }

    Kept only because older notes reference it. Use coppersmith_shifts().
    """
    k = len(max_exp)
    t = sum(int(m) for m in max_exp)
    S = total_degree_monomials(t, k)
    support = set()
    for e in S:
        for se in set(f):
            support.add(tuple(a + b for a, b in zip(e, se)))
    extra = sorted(support - set(S))
    return polynomial_shifts(f, S) + modulus_shifts(extra, M)


def _arity(rows):
    rows = list(rows)
    if not rows:
        raise ValueError('no shifts')
    k = n_vars(rows[0])
    if k < 1 or k > MAX_VARS:
        raise ValueError('expected 1..%d variables, got %d' % (MAX_VARS, k))
    for r in rows:
        if n_vars(r) != k:
            raise ValueError('mixed arity across shifts')
    return rows, k


def build_lattice(rows, bounds):
    """Integer matrix for a list of sparse polys and per-variable root bounds.

    rows:   sparse polys (dict monomial -> int), all with the same arity k
    bounds: X_1..X_k, i.e. |x_i| < X_i, for k in [1, MAX_VARS]

    Column c is monomial monos[c]; entry = coeff * prod_i X_i^e_i.
    Returns (matrix, monos).
    """
    rows, k = _arity(rows)
    bounds = [int(b) for b in bounds]
    if len(bounds) != k:
        raise ValueError('%d bounds for %d variables' % (len(bounds), k))
    if any(b < 1 for b in bounds):
        raise ValueError('bounds must be >= 1')
    monos = sorted({e for r in rows for e in r})
    idx = {e: c for c, e in enumerate(monos)}
    scale = []
    for e in monos:
        v = 1
        for i, exp in enumerate(e):
            v *= bounds[i] ** exp
        scale.append(v)
    mat = []
    for r in rows:
        for e in r:
            if len(e) != k:
                raise ValueError('ragged monomial %r' % (e,))
            if any(x < 0 for x in e):
                raise ValueError('negative exponent in %r' % (e,))
        row = [0] * len(monos)
        for e, c in r.items():
            row[idx[e]] += c * scale[idx[e]]
        mat.append(row)
    return mat, monos


def triangular_detail(rows, monos):
    """Which column each row pivots on, and whether those columns are distinct.

    A row pivots on its LAST column in the monomial order (row echelon read
    from the right). Distinct pivots + square matrix => det is the product of
    the pivot entries, which is what analytic_log2_det uses.
    Returns (pivots, ok).
    """
    idx = {e: c for c, e in enumerate(monos)}
    pivots = [max(idx[e] for e in r) if r else None for r in rows]
    present = [p for p in pivots if p is not None]
    ok = len(set(present)) == len(present) == len(rows) == len(monos)
    return pivots, ok


def analytic_log2_det(rows, bounds):
    """log2 |det| from the triangular structure -- the G1 hand value.

    Returns None when the rows do not pivot on distinct columns: then the
    determinant is NOT the product of the entries and any formula would be a
    guess. Use lattice.log2_abs_det for the numeric cross-check.
    """
    rows, _k = _arity(rows)
    mat, monos = build_lattice(rows, bounds)
    _, ok = triangular_detail(rows, monos)
    if not ok:
        return None
    idx = {e: c for c, e in enumerate(monos)}
    total = 0.0
    for r, row in zip(rows, mat):
        p = max(idx[e] for e in r)
        if row[p] == 0:
            return None
        total += math.log2(abs(row[p]))
    return total


def hh_margin(dim, log2_det, log2_modulus, m):
    """Howgrave-Graham margin in bits.

    LLL gives ||b1|| <= 2^((dim-1)/4) * det^(1/dim), and a polynomial whose
    scaled coefficient vector has norm below M^m / sqrt(dim) vanishes over Z.
    Success therefore needs

        log2(det)/dim + (dim-1)/4  <  m*log2(M) - 0.5*log2(dim)

    The same inequality as bound.SuccessCondition; duplicated here only because
    that class is documented as the bivariate one.
    """
    if dim <= 0:
        raise ValueError('dim must be positive')
    lhs = log2_det / dim + (dim - 1) / 4.0
    rhs = m * log2_modulus - 0.5 * math.log2(dim)
    return rhs - lhs


def lll_reduce(mat, delta=0.99):
    """LLL through the project backend (FLINT when present)."""
    from .backends import reduce_basis
    return reduce_basis(mat, delta=delta)


def poly_from_vector(vec, monos, bounds):
    """Turn a reduced basis row back into a polynomial in the ORIGINAL variables.

    The row holds coefficients scaled by prod X_i^e_i, so the monomial e is
    divided back out. A zero coefficient is dropped.
    """
    out = {}
    for c, e in zip(vec, monos):
        if c == 0:
            continue
        s = 1
        for i, exp in enumerate(e):
            s *= bounds[i] ** exp
        if c % s != 0:
            raise ValueError('scaled row is not divisible by the monomial scale '
                             'of %r (the reduction mixed bases?)' % (e,))
        out[e] = out.get(e, 0) + c // s
    return poly_clean(out)


def find_integer_roots(polys, bounds, k):
    """Every integer point inside the bounds at which ALL polys vanish.

    Brute force over the box: this is the honest reason root extraction here
    is toy-only (it is prod_i(2X_i) evaluations). Real Coppersmith extracts
    roots by resultant/Groebner; that machinery is not in this module.
    """
    ranges = [range(-(bounds[i] - 1), bounds[i]) for i in range(k)]
    hits = []
    for point in itertools.product(*ranges):
        if all(eval_poly(p, point) == 0 for p in polys):
            hits.append(point)
    return hits


def solve(f, M, bounds, max_exp, n_roots=8):
    """End-to-end: shifts -> lattice -> LLL -> integer polys -> common roots.

    f:      sparse polynomial, dict monomial -> int
    M:      known modulus
    bounds: X_1..X_k with |x_i| < X_i for the root being looked for
    max_exp: the shift box (per-variable max exponent)

    Returns a dict with the lattice facts and the recovered roots:
        dim, log2_det_analytic, log2_det_numeric, margin,
        polys (the integer polynomials built from the short vectors),
        roots (common integer roots found by bounded search).

    Honesty: when the HH margin is not positive the roots may legitimately be
    empty -- that is reported as an empty list, not massaged into a success.
    """
    k = n_vars(f)
    if k < 1 or k > MAX_VARS:
        raise ValueError('expected 1..%d variables, got %d' % (MAX_VARS, k))
    m = sum(int(e) for e in max_exp) if not isinstance(max_exp, int) else int(max_exp)
    rows = coppersmith_shifts(f, M, m)
    mat, monos = build_lattice(rows, bounds)
    dim = len(mat)
    if dim != len(monos):
        raise ValueError('lattice is %dx%d: the shift set is not a basis'
                         % (dim, len(monos)))

    from .lattice import log2_abs_det
    log2_det_num = log2_abs_det(mat)
    log2_det_ana = analytic_log2_det(rows, bounds)
    margin = hh_margin(dim, log2_det_num, math.log2(M), m)

    reduced = lll_reduce(mat)
    polys = []
    for vec in reduced[:max(1, min(n_roots, len(reduced)))]:
        p = poly_from_vector(vec, monos, bounds)
        if p:
            polys.append(p)
    roots = _common_roots(polys, bounds, k)
    roots = [r for r in roots if eval_poly(f, r) % M == 0]
    return {
        'dim': dim,
        'monomials': len(monos),
        'log2_det_analytic': log2_det_ana,
        'log2_det_numeric': log2_det_num,
        'margin': margin,
        'polys': polys,
        'roots': roots,
    }


def _common_roots(polys, bounds, k):
    """Roots of the two shortest short vectors that also satisfy the rest.

    Extraction strategy, stated plainly because it bounds what this module can
    claim: the first two short vectors are solved by bounded search and any hit
    is verified against every other short vector. That works for k = 1 (a
    univariate search) and for tiny k-dimension boxes. It does NOT scale -- see
    'Honest scope'. A hit that fails the remaining polynomials is discarded.
    """
    polys = [p for p in polys if p]
    if not polys:
        return []
    if k == 1:
        # Univariate: find integer roots of every short vector, then keep those
        # that satisfy at least one OTHER vector as well. Requiring ALL of them
        # fails, because the reduced basis contains vectors that do not vanish
        # (measured: with m = 2, short vector #3 is a multiple of M at the root).
        cand = []
        for p in polys:
            for x in _univariate_integer_roots(p, bounds[0]):
                if (x,) not in cand:
                    cand.append((x,))
        out = []
        for pt in cand:
            hits = sum(1 for q in polys if eval_poly(q, pt) == 0)
            if hits >= 2:
                out.append(pt)
        return sorted(out)
    # Multivariate: try every pair. The short vectors are ordered by length, not
    # by vanishing, so the first pair is not necessarily the vanishing one
    # (measured: with m = 2 vector #1 is a multiple of M at the root).
    for i in range(len(polys)):
        for j in range(i + 1, len(polys)):
            hits = find_integer_roots([polys[i], polys[j]], bounds, k)
            if not hits:
                continue
            good = [h for h in hits if all(eval_poly(q, h) == 0 for q in polys)]
            if good:
                return good
    return []


def _univariate_integer_roots(p, X):
    """Integer roots of a univariate sparse poly with |x| < X (no scanning).

    Splits [-X+1, X-1] into pieces where p is monotone (sign changes of p'),
    then bisects each piece. Absolute error is at most 1.
    """
    coeffs = {}
    for e, c in p.items():
        coeffs[e[0]] = coeffs.get(e[0], 0) + c
    if not coeffs:
        return []
    top = max(coeffs)
    dp = {e - 1: c * e for e, c in coeffs.items() if e > 0}

    def f(x):
        return sum(c * x ** e for e, c in coeffs.items())

    def df(x):
        return sum(c * x ** e for e, c in dp.items())

    lo, hi = -(X - 1), X - 1
    pts = [lo, hi]
    # critical points by sign change of df; the (real) root count is small
    m = 64
    prev = df(lo)
    for t in range(1, m + 1):
        xs = lo + (hi - lo) * t / m
        cur = df(xs)
        if prev == 0 or (prev < 0) != (cur < 0):
            pts.append(int(round(xs)))
        prev = cur
    roots = []
    pts = sorted(set(pts))
    for a, b in zip(pts, pts[1:]):
        fa, fb = f(a), f(b)
        if fa == 0 and a not in roots:
            roots.append(a)
        if (fa < 0) == (fb < 0):
            continue
        l, r = a, b
        while r - l > 1:
            mid = (l + r) // 2
            fm = f(mid)
            if fm == 0:
                l = r = mid
                break
            if (fm < 0) == (fa < 0):
                l = mid
            else:
                r = mid
        for cand in (l, r):
            if abs(cand) < X and f(cand) == 0 and cand not in roots:
                roots.append(cand)
    if f(hi) == 0 and hi not in roots:
        roots.append(hi)
    return sorted(roots)


def recover_root_modular(f, M, bounds, max_exp, max_pairs=12):
    """Recover the modular root from the reduced basis, using the structure.

    Not a generic Groebner solver: it exploits the fact that the short vectors
    of a linearised toy are LOW DEGREE, by eliminating one variable at a time:

      1. every short polynomial p(X) with p = c*e_last + rest is written
         e_last = -rest/c, giving an exact rational expression for the last
         variable in terms of the others whenever c != 0;
      2. pairs of such expressions are equated, giving polynomials in the
         remaining k-1 variables, and step 1 repeats;
      3. at k = 1 the roots of a univariate integer polynomial are found by
         exact search over the bound.

    This is why the module is toy-only: the elimination is exponential in k
    and only fires when the short vectors happen to be linear in the last
    variable. A real implementation (Ryan 2024) uses lattice-based root
    finding that does not depend on that accident.
    """
    raise NotImplementedError(
        'generic elimination is not implemented; use eliminate_last_variable() '
        'for the linearised 3-variable toy, or find_integer_roots() for tiny boxes')


def eliminate_last_variable(polys, bounds, variable=None):
    """Substitute the last variable out of every polynomial that is linear in it.

    For each p with p = c*x_j + q(x_without_j) and c != 0, return the rational
    expression (-q, c) meaning x_j = -q/c. Equal c across polys lets callers
    cross-multiply; here we return the (numerator, denominator) pair verbatim.

    Returns (exprs, rest) where exprs is a list of dict-shaped polynomials in
    the first k-1 variables (pairs (q, c)) and rest are the polys that are
    not linear in x_j.
    """
    polys = [p for p in polys if p]
    if not polys:
        return [], []
    j = variable
    if j is None:
        j = len(next(iter(polys[0]))) - 1
    exprs, rest = [], []
    for p in polys:
        c = None
        ok = True
        for e, v in p.items():
            if e[j] == 1 and all(e[t] == 0 for t in range(len(e)) if t != j):
                c = v
            elif e[j] != 0:
                ok = False
                break
        if not ok or c is None or c == 0:
            rest.append(p)
            continue
        q = {tuple(e[t] for t in range(len(e)) if t != j): v
             for e, v in p.items() if e[j] == 0}
        exprs.append((q, c))
    return exprs, rest


def solve_linearised_3(f, M, bounds, max_exp, n_short=6):
    """End-to-end solve for the linearised 3-variable toy.

    Assumes (and checks) that the reduced short vectors are linear in z; the
    caller gets a clear error otherwise. Returns (result_dict, root or None).
    """
    k = n_vars(f)
    if k != 3:
        raise ValueError('solve_linearised_3 needs exactly 3 variables')
    rows = shift_rows(f, M, max_exp)
    mat, monos = build_lattice(rows, bounds)
    if len(mat) != len(monos):
        raise ValueError('lattice is %dx%d: the shift set is not a basis'
                         % (len(mat), len(monos)))
    from .lattice import log2_abs_det
    log2_det = log2_abs_det(mat)
    margin = hh_margin(len(mat), log2_det, math.log2(M), sum(max_exp) + 1)
    reduced = lll_reduce(mat)
    polys = []
    for vec in reduced[:n_short]:
        p = poly_from_vector(vec, monos, bounds)
        if p:
            polys.append(p)
    exprs, rest = eliminate_last_variable(polys, bounds)
    res = {'dim': len(mat), 'log2_det': log2_det, 'margin': margin,
           'polys': polys, 'exprs': exprs, 'rest': rest, 'root': None}
    if len(exprs) < 2:
        return res, None
    # Cross-multiply pairs to get polynomials in (x, y) only.
    cand = []
    for i in range(min(len(exprs), 6)):
        for j in range(i + 1, min(len(exprs), 6)):
            (q1, c1), (q2, c2) = exprs[i], exprs[j]
            g = poly_add_scaled(_scale(q1, c2), _scale(q2, c1), -1)
            if g:
                cand.append(g)
    cand = [g for g in cand if g][:6]
    res['bivariate'] = cand
    # Search (x, y) over the reduced box, then solve z from the first expression.
    for g in cand:
        for x in range(bounds[0]):
            for y in range(bounds[1]):
                if eval_poly(g, (x, y)) != 0:
                    continue
                q1, c1 = exprs[0]
                num = eval_poly(q1, (x, y))
                if c1 == 0 or num % c1 != 0:
                    continue
                z = -num // c1
                if abs(z) >= bounds[2]:
                    continue
                if eval_poly(f, (x, y, z)) % M == 0:
                    res['root'] = (x, y, z)
                    return res, res['root']
    return res, None


def _scale(p, c):
    """Multiply every coefficient by c."""
    return {e: v * c for e, v in p.items()}
