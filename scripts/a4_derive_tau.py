"""Symbolic re-derivation of bd_det's asymptotic delta_max(tau).

Exact sums over the symbolic m (sympy), not a numeric fit:
    X-exponent sum A = sum over both blocks of the pivot x-degree
    Y-exponent sum C = sum over both blocks of the pivot y-degree
    e-exponent sum E = sum over both blocks of (m-k)
    width N = #rows = (m+1)(m+2)/2 + (m+1) t
and margin (bits) = m*log2e - 0.5 log2(N)
    - [ A*delta*log2N + C*(0.5 log2N + 2) + E*log2e ] / N - (N-1)/4,
exactly what bd_det.margin computes. Setting margin = 0, taking log2e = log2N
(e ~ N) and keeping the leading order in m gives the closed form
    delta(tau) = (1 + 3t - 3t^2) / (2 (2 + 3t)).
"""
import sympy as sp

m = sp.symbols("m", positive=True)
tau = sp.symbols("tau", positive=True)
d, L = sp.symbols("delta L", positive=True)


def sums(mm, t_expr):
    """Exact (A, C, E, N) for x-shifts (k=0..m, i=0..m-k) and y-shifts
    (k=0..m, j=1..t)."""
    # x block: i runs 0..m-k
    kx = list(range(mm + 1))
    nx = mm - sp.Symbol("k", integer=True, nonnegative=True) + 1
    k = sp.Symbol("k", integer=True, nonnegative=True)
    Ax = sp.summation(nx * (sum(range(mm + 1)) * 0 + 1), (k, 0, mm))  # placeholder
    return None


def direct(mm, t_expr):
    """Same sums, computed from closed-form row counts (no range() on symbols)."""
    # x block: rows indexed by k = 0..m and i = 0..m-k
    #   A_x = sum_k sum_i (i+k),  C_x = sum_k sum_i k,  E_x = sum_k sum_i (m-k)
    #   with the inner sums in closed form: sum_i i = (m-k)(m-k+1)/2, #i = m-k+1
    k = sp.Symbol("k", integer=True, nonnegative=True)
    cnt = mm - k + 1
    Ai = (mm - k) * (mm - k + 1) / 2
    A_x = sp.summation(Ai + k * cnt, (k, 0, mm))
    C_x = sp.summation(k * cnt, (k, 0, mm))
    E_x = sp.summation((mm - k) * cnt, (k, 0, mm))
    N_x = sp.summation(cnt, (k, 0, mm))
    # y block: rows k = 0..m, j = 1..t
    cnt_y = t_expr
    S_j = t_expr * (t_expr + 1) / 2
    A_y = sp.summation(k * cnt_y, (k, 0, mm))
    C_y = sp.summation(S_j + k * cnt_y, (k, 0, mm))
    E_y = sp.summation((mm - k) * cnt_y, (k, 0, mm))
    N_y = (mm + 1) * cnt_y
    A = sp.simplify(A_x + A_y)
    C = sp.simplify(C_x + C_y)
    E = sp.simplify(E_x + E_y)
    N = sp.simplify(N_x + N_y)
    return A, C, E, N


def margin_expr(t_expr):
    A, C, E, N = direct(m, t_expr)
    det = A * d * L + C * (L / 2 + 2) + E * L
    return sp.together(m * L - sp.log(N, 2) / 2 - det / N - (N - 1) / 4), A, C, E, N


def leading_delta(t_expr):
    """Solve margin == 0 for delta and keep the leading order in m."""
    expr, A, C, E, N = margin_expr(t_expr)
    sol = sp.solve(sp.together(sp.numer(sp.together(expr))), d)
    return sp.simplify(sol[0]) if sol else None


def closed_form(t):
    return (1 + 3 * t - 3 * t ** 2) / (2 * (2 + 3 * t))


if __name__ == "__main__":
    A, C, E, N = direct(m, tau * m)
    print("A =", sp.factor(A))
    print("C =", sp.factor(C))
    print("E =", sp.factor(E))
    print("N =", sp.factor(N))
    env = margin_expr(tau * m)[0]
    # drop the low-order terms explicitly, then solve margin = 0 for delta
    env0 = sp.simplify(sp.expand(env).subs({sp.log(m, 2): sp.log(m, 2)}))
    num = sp.together(env0)
    print("margin =", sp.simplify(num))
    sol = sp.solve(sp.Eq(sp.simplify(env0 * m ** 2), 0), d)
    print("delta ->", [sp.simplify(s) for s in sol])
    for s in sol:
        print("   limit m->oo:", sp.simplify(sp.limit(s, m, sp.oo)))
    print("closed form theta=0.5:", closed_form(sp.Rational(1, 2)), "vs limit:",
          sp.simplify(sp.limit(sol[0], m, sp.oo)).subs(tau, sp.Rational(1, 2)))
