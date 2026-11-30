"""Independent checks of the algebraic and analytic steps of the paper.

Sections (labels refer to the paper):
  A  direct spin computation of p(j) from the definition vs. the Cauchy blocks (2)
  B  competing residues: exact factorisation (Section 2.1) and the 5/32 bound
  C  identity (3) and right-Gram positivity (Lemma 2), exact
  D  integer branch: folded Gram (4), M_1 = 5/32, residue identity (5),
     partial fractions and the comparison identity (6), Perron monotonicity
  E  half-integer branch: row-zero bound (8), small cases, exterior-residue
     identity (9), Laplace representations and kernel constants (10)-(11),
     entrywise positivity of H_n
  F  tail: kernel inequalities of Section 5.1 and the final arithmetic (21)
  G  convexity formula of Lemma 2; gamma bounds (13)-(14); Rayleigh ingredients at n=10000
Exact statements use Fractions or SymPy; items marked NUMERICAL use floating
point or mpmath and are consistency checks only.
"""

from fractions import Fraction as Fr
from math import comb, isqrt
import sys

import numpy as np
import mpmath as mp
import sympy as sp

OK = []


def ok(msg):
    OK.append(msg)
    print("PASS", msg, flush=True)


def c(m):
    return Fr(comb(2 * m, m), 4 ** m)


# ---------------------------------------------------------------- A
def spin_ops(N):
    j = N / 2
    m = np.array([j - x for x in range(N + 1)])  # J_z eigenvalue at coordinate x = j - m
    Jz = np.diag(m)
    Jp = np.zeros((N + 1, N + 1))
    for x in range(1, N + 1):  # J_+ |m> ∝ |m+1>, coordinate x-1
        mm = m[x]
        Jp[x - 1, x] = np.sqrt(j * (j + 1) - mm * (mm + 1))
    Jx = (Jp + Jp.T) / 2
    return m, Jx


def p_direct(N):
    m, Jx = spin_ops(N)
    ev, U = np.linalg.eigh(Jx)
    sg = np.array([0.0 if abs(e) < 1e-9 else np.sign(e) for e in ev])
    theta = U @ np.diag((1 + sg) / 2) @ U.T
    Q = np.zeros((N + 1, N + 1), dtype=complex)
    for k in range(3):
        R = np.diag(np.exp(-2j * np.pi * k * m / 3))
        Q += R @ theta @ R.conj().T
    Q /= 3
    return np.linalg.eigvalsh(Q)[-1]


def VW(N):
    """Row weights V_a (x = 2a) and column weights W_b (y = 2b+1) of (2), exact."""
    if N % 2 == 0:
        mm = N // 2
        V = {a: c(a) * c(mm - a) for a in range(mm + 1)}
        W = {b: (2 * b + 1) * (2 * mm - 2 * b - 1) * c(b) * c(mm - b - 1) for b in range(mm)}
    else:
        mm = (N - 1) // 2
        V = {a: (2 * mm + 1 - 2 * a) * c(a) * c(mm - a) for a in range(mm + 1)}
        W = {b: (2 * b + 1) * c(b) * c(mm - b) for b in range(mm + 1)}
    return V, W


def block(N, r):
    V, W = VW(N)
    rows = [a for a in V if (2 * a) % 3 == r]
    cols = [b for b in W if (2 * b + 1) % 3 == r]
    C = np.array([[float(np.sqrt(float(V[a] * W[b]))) / (2 * b + 1 - 2 * a) for b in cols] for a in rows])
    return C


def p_blocks(N):
    best = 0.0
    for r in range(3):
        C = block(N, r)
        if C.size:
            best = max(best, np.linalg.norm(C, 2))
    return (1 + best) / 2


def check_A():
    worst = 0.0
    for N in range(1, 61):
        worst = max(worst, abs(p_direct(N) - p_blocks(N)))
    assert worst < 1e-10, worst
    ok(f"A NUMERICAL: p(j) from the definition equals (1+max_r||C_r||)/2 for 2j=1..60 (max dev {worst:.1e})")
    # full even-odd block is a contraction (sgn(J_x) has norm <= 1)
    worst = 0.0
    for N in range(1, 61):
        V, W = VW(N)
        C = np.array([[float(np.sqrt(float(V[a] * W[b]))) / (2 * b + 1 - 2 * a) for b in W] for a in V])
        worst = max(worst, np.linalg.norm(C, 2))
    assert worst <= 1 + 1e-12
    ok("A NUMERICAL: full even-odd Cauchy block is a contraction for 2j=1..60")
    # numerical order along both branches
    ints = [p_blocks(6 * n) for n in range(0, 21)]
    halfs = [p_blocks(6 * n + 3) for n in range(0, 21)]
    assert all(a < b for a, b in zip(ints, ints[1:]))
    assert all(a > b for a, b in zip(halfs, halfs[1:]))
    ok("A NUMERICAL: strict order on both branches for 0<=n<=20 (j<=123/2)")


# ---------------------------------------------------------------- B
def alpha(k): return c(3 * k) / c(k)
def beta(k): return c(3 * k + 1) / c(k)
def gamma(k): return c(3 * k - 1) / c(k)
def delta(k): return Fr(6 * k + 1, 6 * k + 3) * alpha(k)


def check_B():
    for k in range(0, 300):
        s = 6 * k
        assert alpha(k + 1) / alpha(k) - 1 == Fr(-3, (s + 2) * (s + 4))
        assert beta(k + 1) / beta(k) - 1 == Fr(3, (s + 4) * (s + 8))
        assert delta(k + 1) / delta(k) - 1 == Fr(9 * s + 33, (s + 2) * (s + 4) * (s + 9))
        if k >= 1:
            assert gamma(k + 1) / gamma(k) - 1 == Fr(-(9 * s + 6), s * (s + 2) * (s + 4))
        assert 3 * beta(k) ** 2 < 1 and 3 * delta(k) ** 2 < 1
    assert alpha(1) == Fr(5, 8) and gamma(1) == Fr(3, 4)
    ok("B exact: ratio table of alpha,beta,gamma,delta (k<300); alpha(1)=5/8, gamma(1)=3/4; 3beta^2,3delta^2<1")
    # exact factorisation C_1 = diag(sqrt A) T diag(sqrt B) / 3, checked on squares and signs
    for n in range(1, 13):
        for N, Np in ((6 * n, 2 * n), (6 * n + 3, 2 * n + 1)):
            V, W = VW(N)
            Vp, Wp = VW(Np)
            rows = [i for i in range(n + 1) if (3 * i + 2) in V and 6 * i + 4 <= N]
            cols = [k for k in range(n + 2) if 3 * k in W and 6 * k + 1 <= N]
            for i in rows:
                for k in cols:
                    den = 2 * (3 * k) + 1 - 2 * (3 * i + 2)
                    denp = 2 * k + 1 - 2 * (i + 1)
                    assert den == 3 * denp
                    lhs = V[3 * i + 2] * W[3 * k] / den ** 2
                    if N % 2 == 0:
                        A = gamma(i + 1) * beta(n - i - 1)
                        B = 9 * delta(k) * alpha(n - k)
                    else:
                        A = 3 * gamma(i + 1) * alpha(n - i)
                        B = 3 * delta(k) * beta(n - k)
                    rhs = A * B * Vp[i + 1] * Wp[k] / denp ** 2 / 9
                    assert lhs == rhs, (N, i, k)
            # norm bound numerically (exact bound proved in the paper)
            C1 = block(N, 1)
            if C1.size:
                assert np.linalg.norm(C1, 2) ** 2 < 5 / 32
    ok("B exact: residue-1 block factorises with the stated row/column factors (n<=12, both branches); ||C_1||^2<5/32 (numerical)")


# ---------------------------------------------------------------- C
def check_C():
    for n in range(1, 31):
        for i in range(n + 1):
            num = Fr(1)
            for b in range(n):
                num *= Fr(2 * i - 2 * b - 1, 2)
            den = Fr(1)
            for ii in range(n + 1):
                if ii != i:
                    den *= (i - ii)
            assert num / den == c(i) * c(n - i)
    ok("C exact: residues of identity (3) equal c_i c_{n-i} (n<=30)")
    # right Gram entrywise positive, residue zero, both branches
    for n in range(1, 16):
        for N in (6 * n, 6 * n + 3):
            V, W = VW(N)
            rows = [a for a in V if (2 * a) % 3 == 0]
            cols = [b for b in W if (2 * b + 1) % 3 == 0]
            for b1 in cols:
                for b2 in cols:
                    g = sum(V[a] * Fr(1, (2 * b1 + 1 - 2 * a) * (2 * b2 + 1 - 2 * a)) for a in rows)
                    assert g > 0, (N, b1, b2)
    ok("C exact: residue-zero right Gram entrywise positive (n<=15, both branches)")


# ---------------------------------------------------------------- D
def Vint(n, i): return c(3 * i) * c(3 * (n - i))


def Wint(n, t2):  # t = t2/2, t2 odd
    t = Fr(t2, 2)
    # 36 t (n-t) c_{3t-1/2} c_{3(n-t)-1/2}; 3t-1/2 = (3 t2 - 1)/2 integer
    return 36 * t * (n - t) * c((3 * t2 - 1) // 2) * c((3 * (2 * n - t2) - 1) // 2)


def M_exact(n):
    E = [i for i in range(n + 1) if 2 * i < n]
    M = [[Fr(0)] * len(E) for _ in E]
    for a, i in enumerate(E):
        for b, j in enumerate(E):
            s = Fr(0)
            for t2 in range(1, 2 * n, 2):
                t = Fr(t2, 2)
                Di = 1 / (t - i) - 1 / (t - n + i)
                Dj = 1 / (t - j) - 1 / (t - n + j)
                s += Wint(n, t2) * Di * Dj
            M[a][b] = Vint(n, j) / 72 * s
    return E, M


def check_D():
    E, M = M_exact(1)
    assert M == [[Fr(5, 32)]]
    ok("D exact: M_1 = (5/32)")
    # M_n reproduces the squared norm of the residue-zero block (integer branch)
    for n in range(1, 13):
        E, M = M_exact(n)
        lam = max(np.linalg.eigvals(np.array(M, dtype=float)).real)
        C0 = block(6 * n, 0)
        assert abs(lam - np.linalg.norm(C0, 2) ** 2) < 1e-12
    ok("D NUMERICAL: lambda_max(M_n) = ||C_0||^2 at j=3n (n<=12)")
    # residue identity (5), high precision, n<=5
    mp.mp.dps = 40
    r = lambda z: mp.gamma(3 * z + 1) / mp.gamma(3 * z + mp.mpf(1) / 2)
    worst = mp.mpf(0)
    for n in range(1, 6):
        E, M = M_exact(n)
        for a, i in enumerate(E):
            for b, j in enumerate(E):
                Q = lambda x: r(n + x) / r(x)
                J = lambda x, ii: 1 / (x + ii) - 1 / (x + n - ii)
                P = lambda x: mp.mpf(Vint(n, j).numerator) / Vint(n, j).denominator * Q(x) * J(x, i) * J(x, j)
                term = lambda k: (k + mp.mpf(1) / 3) * P(k + mp.mpf(1) / 3) - (k + mp.mpf(2) / 3) * P(k + mp.mpf(2) / 3)
                A = mp.nsum(term, [0, mp.inf])
                rhs = (1 if i == j else 0) / mp.mpf(9) + mp.sqrt(3) / (9 * mp.pi) * A
                lhs = mp.mpf(M[a][b].numerator) / M[a][b].denominator
                worst = max(worst, abs(lhs - rhs))
    assert worst < mp.mpf(10) ** -25, worst
    ok(f"D NUMERICAL (40 digits): residue identity (5) for n<=5, all i,j (max dev {mp.nstr(worst, 3)})")
    # partial fractions of R and the comparison identity (6), symbolic
    a, n, j = sp.symbols("a n j")
    R = sp.prod([(3 * (a + n) + k) / (3 * (a + n) + k - sp.Rational(1, 2)) for k in (1, 2, 3)])
    d = [sp.Rational(1, 6), sp.Rational(1, 2), sp.Rational(5, 6)]
    A = [sp.Rational(5, 16), sp.Rational(1, 8), sp.Rational(1, 16)]
    Rpf = 1 + sum(Av / (a + n + dv) for Av, dv in zip(A, d))
    assert sp.simplify(R - Rpf) == 0
    Rm = Rpf.subs(a, -j)
    Jp = 1 / (a + j) - 1 / (a + n + 1 - j)
    Jn = 1 / (a + j) - 1 / (a + n - j)
    lhs = Rpf * Jp - Rm * Jn
    rhs = 1 / (a + n - j) * (Rpf / (a + n + 1 - j) - (n - 2 * j) * sum(Av / ((n - j + dv) * (a + n + dv)) for Av, dv in zip(A, d)))
    assert sp.simplify(sp.together(lhs - rhs)) == 0
    # V_{n,j}/V_{n+1,j} = R(-j)
    for nn in range(1, 12):
        for jj in range(0, nn):
            assert Vint(nn, jj) / Vint(nn + 1, jj) == Fr(str(Rm.subs({n: nn, j: jj})))
    ok("D exact/symbolic: partial fractions of R, weight ratio R(-j), comparison identity (6)")
    # coefficient condition for i=j=0
    nn = sp.symbols("nn", positive=True)
    for k in range(1, 200):
        s = sum(Fr(k * (k + 1)) * Fr(str(Av)) / (k + Fr(str(dv))) ** 2 for Av, dv in zip(A, d))
        assert s < 1 and s < Fr(k + 1, 2 * k)
    ok("D exact: sum n(n+1)A_nu/(n+d_nu)^2 < (n+1)/(2n) <= 1 (n<200; proved for all n in the text)")
    # Perron monotonicity of lambda_max(M_n), numerical, larger n
    lams = []
    for nn in range(1, 61):
        E = [i for i in range(nn + 1) if 2 * i < nn]
        ts = np.arange(1, 2 * nn, 2) / 2
        Vf = np.array([float(Vint(nn, i)) for i in E])
        Wf = np.array([float(Wint(nn, t2)) for t2 in range(1, 2 * nn, 2)])
        D = np.array([[1 / (t - i) - 1 / (t - nn + i) for t in ts] for i in E])
        Mf = (D * Wf) @ D.T * Vf[None, :] / 72
        lams.append(max(np.linalg.eigvals(Mf).real))
    assert all(x < y for x, y in zip(lams, lams[1:]))
    ok("D NUMERICAL: lambda_max(M_n) strictly increasing for 1<=n<=60")


# ---------------------------------------------------------------- E
def Vh(n, i): return (6 * (n - i) + 3) * c(3 * i) * c(3 * (n - i) + 1)


def check_E():
    # row-zero bound (8)
    cs = [Fr(1)]
    for b in range(1, 60):
        cs.append(cs[-1] * (2 * b - 1) / (2 * b))
    twenty = Fr(7, 11) * sum(cs[b] / (2 * b + 1) for b in range(1, 59, 3))
    assert (twenty * 10 ** 6).__floor__() == 158761 and twenty > Fr(79, 500)
    vals = []
    for n in range(0, 19):
        mm = 3 * n + 1
        v = (2 * mm + 1) * c(mm) * sum(c(b) * c(mm - b) / (2 * b + 1) for b in range(1, mm + 1, 3))
        S2 = sum(Vh(n, 0) * Vh(n, j) / (36 * (Fr(2 * n + 1, 2) - j) ** 2) for j in range(n + 1))
        assert v == S2
        vals.append(v)
    assert min((v * 10 ** 6).__floor__() for v in vals) == 176715
    assert min(vals) > Fr(79, 500)
    # 79/500 > 35/(128 sqrt 3) > 5/32 by squaring
    assert Fr(79, 500) ** 2 * 3 > Fr(35, 128) ** 2 and Fr(35, 128) ** 2 > Fr(5, 32) ** 2 * 3
    ok("E exact: (S_n^2)_00 formula (8) for n<=18; floors 158761 and 176715; 79/500 > 35/(128 sqrt3) > 5/32")
    # small cases
    assert Vh(0, 0) / (6 * Fr(1, 2)) == Fr(1, 2)  # S_0 = V_0/(6 L), L = 1/2
    assert Vh(0, 0) == Fr(3, 2) and Vh(1, 0) == Fr(315, 128) and Vh(1, 1) == Fr(15, 32)
    L = sp.Rational(3, 2)
    V0, V1 = sp.Rational(315, 128), sp.Rational(15, 32)
    S1 = sp.Matrix([[V0 / (6 * L), sp.sqrt(V0 * V1) / (6 * (L - 1))], [sp.sqrt(V0 * V1) / (6 * (L - 1)), V1 / (6 * (L - 2))]])
    ev = max(S1.eigenvals().keys(), key=lambda e: float(e))
    p = sp.nsimplify(sp.simplify((1 + ev) / 2))
    assert sp.simplify(p - (271 + 5 * sp.sqrt(457)) / 512) == 0 and 25 * 457 < 113 ** 2
    ok("E exact: p(3/2)=3/4, p(9/2)=(271+5 sqrt457)/512 < 3/4")
    # exterior-residue identity (9), 40 digits, n<=3
    mp.mp.dps = 40
    r = lambda z: mp.gamma(3 * z + 1) / mp.gamma(3 * z + mp.mpf(1) / 2)
    worst = mp.mpf(0)
    for n in range(0, 4):
        L = n + mp.mpf(1) / 2
        Vf = [mp.mpf(Vh(n, i).numerator) / Vh(n, i).denominator for i in range(n + 1)]
        S = mp.matrix(n + 1, n + 1)
        for i in range(n + 1):
            for jj in range(n + 1):
                S[i, jj] = mp.sqrt(Vf[i] * Vf[jj]) / (6 * (L - i - jj))
        H = S * S - mp.eye(n + 1) / 9
        for i in range(n + 1):
            for jj in range(n + 1):
                PL = lambda z: z / (r(z) * r(L + z) * (z + i) * (z + jj))
                PR = lambda z: r(z) / z * r(L + z) / ((z + L - i) * (z + L - jj))
                AL = mp.nsum(lambda k: PL(k + mp.mpf(1) / 3) - PL(k + mp.mpf(2) / 3), [0, mp.inf])
                BR = mp.nsum(lambda k: PR(k + mp.mpf(1) / 6) - PR(k + mp.mpf(5) / 6), [0, mp.inf])
                val = mp.sqrt(3) * mp.sqrt(Vf[i] * Vf[jj]) * (AL / (18 * mp.pi) + BR / (162 * mp.pi))
                worst = max(worst, abs(val - H[i, jj]))
                # V_i = 2 r(L-i)/(pi r(i))
        for i in range(n + 1):
            worst = max(worst, abs(Vf[i] - 2 * r(L - i) / (mp.pi * r(i))))
    assert worst < mp.mpf(10) ** -20, worst
    ok(f"E NUMERICAL (40 digits): exterior-residue identity (9) and V_i=2r(L-i)/(pi r(i)) for n<=3 (max dev {mp.nstr(worst, 3)})")
    # Laplace representations (10)
    for x in (mp.mpf("0.3"), mp.mpf(1) / 3, mp.mpf("2.7")):
        a_star = 1 / r(x)
        lap = mp.quad(lambda v: mp.exp(-x * v) * mp.exp(-v / 6) / (3 * mp.sqrt(mp.pi) * mp.sqrt(-mp.expm1(-v / 3))), [0, 1, mp.inf])
        q = r(x) / x
        lapq = mp.quad(lambda v: mp.exp(-x * v) / (mp.sqrt(mp.pi) * mp.sqrt(-mp.expm1(-v / 3))), [0, 1, mp.inf])
        assert abs(a_star - lap) < mp.mpf(10) ** -15 and abs(q - lapq) < mp.mpf(10) ** -15
    ok("E NUMERICAL: Laplace representations of a_* and q (10)")
    # kernels: closed forms (symbolic)
    y = sp.symbols("y", positive=True)
    z = sp.exp(-y / 3)
    D = 1 + z + z ** 2
    kA = -sp.diff(1 / (1 + 2 * sp.cosh(y / 3)), y)
    kB = sp.sinh(y / 3) / sp.sinh(y / 2)
    kBz = -sp.diff(kB, y)
    FL = (1 - z ** 2) / D ** 2
    FR = (1 + z) / D
    GR = (1 - z) * (1 + 3 * z + z ** 2) / (6 * D ** 2)
    for expr in (kA - z * FL / 3, kB - sp.exp(-y / 6) * FR, kBz - sp.exp(-y / 6) * GR):
        for yy in (sp.Rational(1, 7), 1, 3, 11):
            assert abs(sp.N(expr.subs(y, yy), 40)) < 1e-35
    sB = sp.simplify((sp.exp(-y / 6) - sp.exp(-5 * y / 6)) / (1 - sp.exp(-y)) - kB)
    assert all(abs(sp.N(sB.subs(y, yy), 40)) < 1e-35 for yy in (sp.Rational(1, 3), 2, 5))
    ok("E symbolic/40-digit: kernel identities A -> e^{-y/3}F_L/3, B -> e^{-y/6}F_R, B(zP) -> e^{-y/6}G_R")
    # constants of (11): a_*(1/3)=sqrt(pi)/2, q(1/6)=3 sqrt(pi), q(1/2)/q(1/6)=1/2, M_L, M_R
    zz = sp.symbols("zz")
    rr = lambda w: sp.gamma(3 * w + 1) / sp.gamma(3 * w + sp.Rational(1, 2))
    assert sp.simplify(1 / rr(sp.Rational(1, 3)) - sp.sqrt(sp.pi) / 2) == 0
    assert sp.simplify(rr(sp.Rational(1, 6)) / sp.Rational(1, 6) - 3 * sp.sqrt(sp.pi)) == 0
    assert sp.simplify((rr(sp.Rational(1, 2)) / sp.Rational(1, 2)) / (rr(sp.Rational(1, 6)) / sp.Rational(1, 6)) - sp.Rational(1, 2)) == 0
    ML = sp.sqrt(3) / (18 * sp.pi) * (2 / sp.pi) * sp.Rational(1, 3) * (sp.sqrt(sp.pi) / 2)
    MR = sp.sqrt(3) / (162 * sp.pi) * (2 / sp.pi) * 3 * sp.sqrt(sp.pi)
    assert sp.simplify(MR - sp.sqrt(3) / (27 * sp.pi ** sp.Rational(3, 2))) == 0 and sp.simplify(ML - MR / 2) == 0
    ok("E symbolic: kernel constants M_R = sqrt3/(27 pi^{3/2}), M_L = M_R/2 from (9)-(10)")
    # entrywise positivity of H_n (numerical, float64) and positivity of top eigenvector
    for n in range(1, 301):
        i = np.arange(n + 1)
        Vf = np.array([float(Vh(n, int(k))) for k in i]) if n <= 60 else None
        if Vf is None:
            lc = [0.0]
            for m in range(1, 3 * n + 2):
                lc.append(lc[-1] + np.log((2 * m - 1) / (2 * m)))
            Vf = np.array([(6 * (n - k) + 3) * np.exp(lc[3 * k] + lc[3 * (n - k) + 1]) for k in i])
        S = np.sqrt(np.outer(Vf, Vf)) / (6 * (n + 0.5 - i[:, None] - i[None, :]))
        H = S @ S - np.eye(n + 1) / 9
        assert H.min() > 0, n
        w = np.linalg.eigh(S @ S)[1][:, -1]
        w = w * np.sign(w[0])
        assert w.min() > 0
    ok("E NUMERICAL: H_n entrywise positive and top eigenvector positive for 1<=n<=300")


# ---------------------------------------------------------------- F
def check_F():
    zs = sp.symbols("z", nonnegative=True)
    D = 1 + zs + zs ** 2
    FL = (1 - zs ** 2) / D ** 2
    FR = (1 + zs) / D
    GR = (1 - zs) * (1 + 3 * zs + zs ** 2) / (6 * D ** 2)
    num = sp.factor(sp.simplify(sp.diff(GR, zs) * 6 * D ** 3))
    assert sp.expand(num - (-10 * zs - 9 * zs ** 2 + 3 * zs ** 3 + zs ** 4)) == 0
    assert sp.expand(D - 3 * zs - (1 - zs) ** 2) == 0
    assert sp.expand(D ** 2 - 3 * (2 * zs ** 2 + zs ** 3) - (1 - zs) * (1 + 3 * zs - zs ** 3)) == 0
    yy = sp.symbols("yy", positive=True)
    integral = sp.integrate((sp.exp(-yy / 3) * FL.subs(zs, sp.exp(-yy / 3))).rewrite(sp.exp), (yy, 0, sp.oo))
    assert sp.simplify(integral - 1) == 0
    grid = np.linspace(0, 1, 20001)
    f = sp.lambdify(zs, [FL, FR, GR, sp.diff(FL, zs), sp.diff(FR, zs), sp.diff(GR, zs)], "numpy")
    vals = f(grid)
    assert np.all(np.diff(vals[0]) < 0) and np.all(np.diff(vals[1]) < 0) and np.all(np.diff(vals[2]) < 0)
    assert vals[0][0] == 1 and vals[1][0] == 1 and abs(vals[2][0] - 1 / 6) < 1e-15
    lips = [np.max(np.abs(grid * vals[k]) / 3) for k in (3, 4, 5)]
    assert lips[0] <= 0.5 and lips[1] <= 1 / 9 + 1e-12 and lips[2] <= 1
    assert np.all(vals[1] >= 1 - grid / 3 - 1e-15)
    ok(f"F symbolic+grid: kernel monotonicity, bounds 1,1,1/6, Lipschitz in y <= 1/2,1/9,1 (grid max {lips[0]:.4f},{lips[1]:.4f},{lips[2]:.4f}), F_R>=1-z/3, int e^(-s/3)F_L=1")
    # final arithmetic (5.10)-(5.11)
    root = isqrt(10000)
    assert 75 + Fr(130, 3) + 2 - Fr(7, 5) * root == -Fr(59, 3)
    x = [Fr(3, 4), Fr(5)]
    assert max(a * b / (a + b) for a in x for b in x) == Fr(5, 2)
    assert max(1 / (a + b) for a in x for b in x) == Fr(2, 3)
    assert Fr(5, 36) * Fr(5, 6) * 200 * Fr(100, 99) ** 2 < 24 and Fr(5, 36) * Fr(1, 2) * 100 * Fr(5, 4) ** 2 < 11
    assert Fr(1, 6) * (1 + Fr(1, 60000)) + Fr(1, 9) + Fr(1, 10000) + Fr(1, 6) < Fr(1, 2)
    # sigma bounds used in (5.8)
    s_lo2 = Fr(79, 500)
    # h/sigma = sigma - 1/(9 sigma) increasing; at sigma^2 = 5/32: compare (sigma^2 - 1/9)^2 / sigma^2 >= (65/576)^2
    assert (Fr(5, 32) - Fr(1, 9)) ** 2 / Fr(5, 32) >= Fr(65, 576) ** 2 and s_lo2 > Fr(5, 32)
    assert Fr(1, 2) - Fr(2, 9) == Fr(5, 18)
    assert Fr(65, 576) * 9 * Fr(100, 101) > 1 and Fr(5, 18) * Fr(5, 3) * 10 < 5
    ok("F exact: final sign arithmetic (-59/3), ratio bounds 5/2 and 2/3, kernel constants 24 and 11, sigma-ratio bounds")


# ---------------------------------------------------------------- G
def check_G():
    # Delta^2 h formula used in Lemma 2 (half-integer convexity), exact
    h = lambda k: (2 * k + 1) * beta(k)
    for k in range(0, 200):
        d2 = h(k + 2) - 2 * h(k + 1) + h(k)
        assert d2 == Fr(3 * (6 * k + 35), (6 * k + 4) * (6 * k + 8) * (6 * k + 10) * (6 * k + 14)) * beta(k)
        assert h(k + 1) > h(k)
    ok("G exact: Delta^2 h(k) formula and monotonicity of h(k)=(2k+1)beta(k) (k<200)")
    # gamma-function bounds (13)-(14) on a grid, NUMERICAL (mpmath, 30 digits)
    mp.mp.dps = 30
    cfun = lambda x: mp.gamma(x + mp.mpf(1) / 2) / (mp.sqrt(mp.pi) * mp.gamma(x + 1))
    dc = lambda x: mp.digamma(x + 1) - mp.digamma(x + mp.mpf(1) / 2)
    gfun = lambda x: mp.gamma(3 * x + mp.mpf(5) / 2) / mp.gamma(3 * x + 2)
    xs = [mp.mpf(k) / 8 for k in range(0, 81)] + [mp.mpf(10) ** e for e in range(1, 7)]
    for x in xs:
        assert 1 / (2 * (x + mp.mpf(1) / 2)) <= dc(x) <= 1 / (2 * (x + mp.mpf(1) / 4))
        assert abs(mp.diff(dc, x)) <= 1 / (2 * (x + mp.mpf(1) / 4) ** 2)
        assert (x + mp.mpf(1) / 2) ** -0.5 <= mp.sqrt(mp.pi) * cfun(x) <= (x + mp.mpf(1) / 4) ** -0.5
        gx = gfun(x)
        assert mp.sqrt(3 * (x + mp.mpf(1) / 2)) <= gx <= mp.sqrt(3 * (x + mp.mpf(3) / 5))
        lg = mp.diff(lambda t: mp.log(gfun(t)), x)
        assert 0 < lg <= 1 / (2 * (x + mp.mpf(1) / 2))
        assert abs(mp.diff(lambda t: mp.log(gfun(t)), x, 2)) <= (x + mp.mpf(1) / 2) ** -2
    ok("G NUMERICAL: gamma bounds (13)-(14) on a grid of 87 points in [0,10^6]")
    # Rayleigh-quotient ingredients at n = 10000 (NUMERICAL): ||P||^2<18, ||Q||^2<9, <P,Q><1/4, row-sum bound
    from scipy.special import gammaln
    n = 10000
    i = np.arange(n + 1, dtype=float)
    k = n - i
    la = gammaln(3 * i + 0.5) - gammaln(3 * i + 1)        # log a_*(i)
    lg = gammaln(3 * k + 2.5) - gammaln(3 * k + 2)         # log g(k)
    lgn = gammaln(3 * n + 2.5) - gammaln(3 * n + 2)
    l2 = np.exp(la + lg - lgn)
    P2 = np.sum(l2 / (i + 1 / 3) ** 2)
    Q2 = np.sum(np.exp(2 * lgn) * l2 / (k + 2 / 3) ** 2)
    PQ = np.sum(np.exp(la + lg) / ((i + 1 / 3) * (k + 2 / 3)))
    assert P2 < 18 and Q2 < 9 and PQ < 0.25
    ok(f"G NUMERICAL: at n=10000, ||P||^2={P2:.3f}<18, ||Q||^2={Q2:.3f}<9, <P,Q>={PQ:.4f}<1/4")


if __name__ == "__main__":
    if not __debug__:
        sys.exit("assertions must be enabled")
    for f in (check_A, check_B, check_C, check_D, check_E, check_F, check_G):
        f()
    print(f"ALL {len(OK)} CHECKS PASSED")
