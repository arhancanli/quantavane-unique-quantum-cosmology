#!/usr/bin/env python3
"""Exact checks of the algebraic identities in the paper
"When does a homogeneous quantum universe have exactly one evolution?"
Python 3.9 or newer, standard library only, exact rational arithmetic, well under a second.
Polynomials are dictionaries {monomial: Fraction}. A derivation is given by its values on the variables, so differential
identities become polynomial identities. Controls are wrong versions; the program must reject each of them.
Not checked here: estimates, limits, existence of solutions, functional analysis. They are proved in the paper."""
from fractions import Fraction as Q
import sys

class P:
    def __init__(s, d=None): s.d = {k: v for k, v in (d or {}).items() if v}
    @staticmethod
    def of(x): return x if isinstance(x, P) else P({(): Q(x)})
    def __add__(s, o):
        d = dict(s.d)
        for k, v in P.of(o).d.items(): d[k] = d.get(k, 0) + v
        return P(d)
    __radd__ = __add__
    def __neg__(s): return P({k: -v for k, v in s.d.items()})
    def __sub__(s, o): return s + (-P.of(o))
    def __rsub__(s, o): return P.of(o) - s
    def __mul__(s, o):
        d = {}
        for k, v in s.d.items():
            for l, w in P.of(o).d.items():
                e = dict(k)
                for x, n in l: e[x] = e.get(x, 0) + n
                m = tuple(sorted((x, n) for x, n in e.items() if n))
                d[m] = d.get(m, 0) + v * w
        return P(d)
    __rmul__ = __mul__
    def __pow__(s, n):
        r = P.of(1)
        for _ in range(n): r = r * s
        return r
    def zero(s): return not s.d

def var(names): return [P({((x, 1),): Q(1)}) for x in names.split()]
def der(p, rule):
    """derivation with the given values on variables; variables that are not listed are constants"""
    r = P()
    for k, v in p.d.items():
        for i, (x, n) in enumerate(k):
            if x in rule:
                rest = P({k[:i] + (((x, n - 1),) if n != 1 else ()) + k[i + 1:]: v * n})
                r = r + rest * rule[x]
    return r

bad = []
def check(name, ok):
    print(("ok        " if ok else "FAILED    ") + name)
    if not ok: bad.append(name)
def control(name, accepted):
    print(("rejected  " if not accepted else "FAILED    ") + "control: " + name)
    if accepted: bad.append(name)
h = Q(1, 2)

# 1. Scalar curvature of a left-invariant metric, computed from the structure constants of an orthonormal frame
def scalar_curvature(l):
    c = [[[Q(0)] * 3 for _ in range(3)] for _ in range(3)]          # [e_i,e_j] = sum c[i][j][k] e_k
    for i, j, k in ((0, 1, 2), (1, 2, 0), (2, 0, 1)): c[i][j][k] = l[k]; c[j][i][k] = -l[k]
    g = [[[h * (c[i][j][k] - c[j][k][i] + c[k][i][j]) for k in range(3)] for j in range(3)] for i in range(3)]
    s = Q(0)                                                         # nabla_{e_i} e_j = sum g[i][j][k] e_k
    for i in range(3):
        for j in range(3):
            for m in range(3):
                s += g[j][j][m] * g[i][m][i] - g[i][j][m] * g[j][m][i] - c[i][j][m] * g[m][j][i]
    return s
def Uc(n, A, B, C):                                                  # A=a^2, B=b^2, C=c^2
    return (n[0]*A)*(n[0]*A) + (n[1]*B)*(n[1]*B) + (n[2]*C)*(n[2]*C) - 2*n[0]*n[1]*A*B - 2*n[1]*n[2]*B*C - 2*n[2]*n[0]*C*A
types = {"I": (0, 0, 0), "II": (1, 0, 0), "VI0": (1, -1, 0), "VII0": (1, 1, 0), "VIII": (1, 1, -1), "IX": (1, 1, 1)}
pts = [(Q(2), Q(3), Q(5)), (Q(1, 2), Q(7, 3), Q(4, 5)), (Q(1), Q(1), Q(1)), (Q(9, 4), Q(2, 7), Q(11, 3))]
def curv_ok(sign):
    for n in types.values():
        for a, b, c in pts:
            l = (n[0]*a/(b*c), n[1]*b/(c*a), n[2]*c/(a*b))
            if scalar_curvature(l) != sign * h * Uc(n, a*a, b*b, c*c) / (a*b*c)**2: return False
    return True
check("curvature: R = -(1/2) exp(-6 alpha) U_c, six types, from the connection", curv_ok(-1))
control("curvature with the opposite sign", curv_ok(+1))
A, B, C = var("A B C")
listed = {"I": P(), "II": A**2, "VI0": (A+B)**2, "VII0": (A-B)**2, "VIII": (A-B)**2 + C**2 + 2*C*(A+B),
          "IX": A**2 + B**2 + C**2 - 2*A*B - 2*B*C - 2*C*A}
check("Table 1: U_c of the six types", all((Uc(n, A, B, C) - listed[t]).zero() for t, n in types.items()))

# 2. Legendre transform: 12 v H = -(p_al^2-p_+^2-p_-^2-U)+6 p_phi^2, v=exp(3 alpha), N=1, U=3U_c+12 Lam v^2
v, x0, x1, x2, x3, uc, lam = var("v x0 x1 x2 x3 uc lam")
kin = v*(-3*x0**2 + 3*x1**2 + 3*x2**2 + h*x3**2)
p0, p1, p2, p3 = -6*v*x0, 6*v*x1, 6*v*x2, v*x3
lhs = 12*v*(p0*x0 + p1*x1 + p2*x2 + p3*x3 - kin) + 3*uc + 12*lam*v**2        # -12 v^2 (R/2 - Lam) = 3 U_c + 12 Lam v^2
def ham(sg): return -(p0**2 - p1**2 - p2**2 - (3*uc + sg*12*lam*v**2)) + 6*p3**2
check("Hamiltonian constraint (4)", (lhs - ham(1)).zero())
control("constraint with the wrong sign of Lambda", (lhs - ham(-1)).zero())

# 3. Covectors (m, k_+, k_-/sqrt 3) and their products
def ip(u, w): return -u[0]*w[0] + u[1]*w[1] + 3*u[2]*w[2]
def lin(*t): return tuple(sum(r*u[i] for r, u in t) for i in range(3))
X = [(1, 1, 1), (1, 1, -1), (1, -2, 0)]
al = (1, 0, 0); W = [lin((4, u)) for u in X]
check("norms (7): 48, 0, -16, -36", [ip(W[0], W[0]), ip(W[1], W[1]), ip(W[2], W[2])] == [48]*3
      and all(ip(lin((2, X[i]), (2, X[j])), lin((2, X[i]), (2, X[j]))) == 0 for i, j in ((0, 1), (1, 2), (2, 0)))
      and ip(lin((4, al)), lin((4, al))) == -16 and ip(lin((6, al)), lin((6, al))) == -36)
check("mean of the three curvature walls is 4 alpha", lin((Q(1, 3), W[0]), (Q(1, 3), W[1]), (Q(1, 3), W[2])) == (4, 0, 0))
l8 = (4, -2, 0)
check("type VIII: c^2 a b has the timelike covector 4 alpha - 2 beta_+, norm -12", lin((2, X[2]), (1, X[0]), (1, X[1])) == l8 and ip(l8, l8) == -12)
gram = [[ip(u, w) for w in W] for u in W]
check("Gram matrix of the curvature walls = 24 (2,-2,-2; ...)", gram == [[48 if i == j else -48 for j in range(3)] for i in range(3)])
check("one exponential, norm -36+6 g^2, vanishes at g^2 = 6", -36 + 6*6 == 0)

# 4. Derivatives of the walls. al: all factors, plus: beta_+, minus: beta_-/sqrt 3
Da = {"A": 2*A, "B": 2*B, "C": 2*C}; Dp = {"A": 2*A, "B": 2*B, "C": -4*C}; Dm = {"A": 2*A, "B": -2*B}
check("d U_c/d alpha = 4 U_c for all types", all((der(u, Da) - 4*u).zero() for u in listed.values()))
def lightlike(u): return (der(u, Da) - der(u, Dp)).zero()
check("types VI0 and VII0: (d_alpha - d_beta+) U = 0", lightlike(listed["VI0"]) and lightlike(listed["VII0"]))
control("the same lightlike symmetry for type VIII", lightlike(listed["VIII"]))
control("the same lightlike symmetry for type IX", lightlike(listed["IX"]))
u9 = listed["IX"]
check("type IX: (d_alpha - d_beta+) U_c = 12 c^2(c^2-a^2-b^2)", (der(u9, Da) - der(u9, Dp) - 12*C*(C-A-B)).zero())
check("type IX: critical points, a^2(a^2-b^2-c^2)-b^2(b^2-a^2-c^2) = (a^2-b^2)(a^2+b^2-c^2)", (A*(A-B-C) - B*(B-A-C) - (A-B)*(A+B-C)).zero())
check("type IX: U_c = (a^2-b^2-c^2)^2 - 4 b^2 c^2, and U_c = -3 at a=b=c=1", (u9 - (A-B-C)**2 + 4*B*C).zero() and Uc((1, 1, 1), Q(1), Q(1), Q(1)) == -3)
a, b, c = var("a b c")
check("type VIII: U_c - 4 c^2 a b is a sum of squares", (Uc((1, 1, -1), a*a, b*b, c*c) - 4*c*c*a*b - (a*a-b*b)**2 - c**4 - 2*c*c*(a-b)**2).zero())
V6 = var("V6")[0]; Uf = 3*u9 + 12*lam*V6; D6 = dict(Da); D6["V6"] = 6*V6
check("Lambda>0: dU/d alpha = 6U - 6 U_c", (der(Uf, D6) - 6*Uf + 6*u9).zero())

# 5. Energy identities as identities between derivatives of a real function f(t,y1,y2), with f_tt = Lap f - U f - F
f, ft, f1, f2, ft1, ft2, f11, f12, f22, U, Ut, U1, U2, F = var("f ft f1 f2 ft1 ft2 f11 f12 f22 U Ut U1 U2 F")
Y0, Y1, Y2, m, k1, k2, M = var("Y0 Y1 Y2 m k1 k2 M")
ftt = f11 + f22 - U*f - F
dt = {"f": ft, "ft": ftt, "f1": ft1, "f2": ft2, "U": Ut, "M": -m*M}
d1 = {"f": f1, "ft": ft1, "f1": f11, "f2": f12, "U": U1, "M": k1*M}
d2 = {"f": f2, "ft": ft2, "f1": f12, "f2": f22, "U": U2, "M": k2*M}
e = h*(ft**2 + f1**2 + f2**2 + U*f**2); Xf = Y0*ft + Y1*f1 + Y2*f2; Yf = Y1*f1 + Y2*f2
dens = Y0*e + ft*Yf; lagr = h*(ft**2 - f1**2 - f2**2 - U*f**2)
j1 = Y0*ft*f1 + Y1*lagr + Yf*f1; j2 = Y0*ft*f2 + Y2*lagr + Yf*f2
def en(r): return (der(dens, dt) - der(j1, d1) - der(j2, d2) - r*(Y0*Ut + Y1*U1 + Y2*U2)*f**2 + F*Xf).zero()
check("energy identity (10)", en(h))
control("energy identity without the factor 1/2", en(Q(1)))
no = lambda p: P({k: w for k, w in p.d.items() if not any(x == "F" for x, _ in k)})     # F = 0
kf = k1*f1 + k2*f2
vir1 = der(M*e, dt) - der(M*ft*f1, d1) - der(M*ft*f2, d2) + m*M*e + M*ft*kf - h*M*Ut*f**2
check("identity (14) with the weight exp(-l)", no(vir1).zero())
def v2(r): return no(der(M*f*ft, dt) - der(M*f*f1, d1) - der(M*f*f2, d2) - M*(ft**2 - f1**2 - f2**2 - U*f**2) + M*f*kf + r*m*M*f*ft).zero()
check("identity (16) with the weight exp(-l)", v2(1))
control("identity (16) without the last term", v2(0))

# 6. Type IX motion: al'=2p, beta'=-2 p_beta, p'=dU; r = p_-/sqrt 3
p, q1, r = var("p q1 r")
flow = {"p": 4*u9, "q1": der(u9, Dp), "r": der(u9, Dm), "A": A*(4*p - 4*q1 - 12*r), "B": B*(4*p - 4*q1 + 12*r), "C": C*(4*p + 8*q1)}
check("type IX: the energy is conserved", der(p**2 - q1**2 - 3*r**2 - u9, flow).zero())
check("type IX: (ln ab)'' = 48 c^2(c^2-a^2-b^2)", (der(4*p - 4*q1, flow) - 48*C*(C-A-B)).zero())
q, w1, w2, Z = var("q w1 w2 Z")                                      # rescaled motion (19); w2 = pi_-/sqrt 3, Z = E exp(-4 alpha)
resc = {"q": 4*u9 - 4*q**2, "w1": der(u9, Dp) - 4*q*w1, "w2": der(u9, Dm) - 4*q*w2,
        "A": A*(-4*w1 - 12*w2), "B": B*(-4*w1 + 12*w2), "C": 8*C*w1, "Z": -8*q*Z}
pi2 = w1**2 + 3*w2**2; con = q**2 - pi2 - u9 - Z
check("rescaled motion preserves its constraint", (der(con, resc) + 8*q*con).zero())
def kk(n): return (der(pi2 + u9, resc) + n*q*pi2).zero()
check("k = |pi|^2 + W satisfies k' = -8 q |pi|^2", kk(8))
control("k' = -4 q |pi|^2", kk(4))

# 7. Rotationally symmetric models: orthogonal covectors, separation (18)
s3, s1 = (4, -8, 0), (4, -2, 0)
check("symmetric IX and VIII: walls 4al-8b (norm 48) and 4al-2b (norm -12) are orthogonal", (ip(s3, s3), ip(s1, s1), ip(s3, s1)) == (48, -12, 0))
control("4al-8b and 4al are orthogonal", ip(s3, (4, 0, 0)) == 0)
al_, be = var("al be")
check("(tau, xi) is a Lorentz transformation of (alpha, beta_+)", ((-1*(2*al_-be)**2 + (al_-2*be)**2) - 3*(be**2 - al_**2)).zero())
check("symmetric IX and VIII: U = 3c^4 -+ 12 a^2c^2 for a=b", (3*Uc((1, 1, 1), A, A, C) - 3*C**2 + 12*A*C).zero() and (3*Uc((1, 1, -1), A, A, C) - 3*C**2 - 12*A*C).zero())

# 8. Ordering constant: G^-1 d(G^2 d(G^-1 g)) = g'' - K^2 g with G = exp(K alpha); K = s(D-2)/4
K, G, g0, g1, g2 = var("K G g0 g1 g2"); Gi = P({(("G", -1),): Q(1)})
da = {"G": K*G, "g0": g1, "g1": g2}
check("Laplace-Beltrami ordering gives nu = s(D-2)/4", (Gi*der(G*G*der(Gi*g0, da), da) - g2 + K*K*g0).zero())

# 9. Solvable case 1, a timelike wall in one variable: p^2 - e^{2x} + 1/4. E = e^x, H = e^{-x/2}, S, c0 = sin E, cos E (or sinh, cosh)
E, H, S, c0 = var("E H S c0")
def solv(sign):                                                      # sign -1: sin, cos;  +1: sinh, cosh
    d = {"E": E, "H": -h*H, "S": E*c0, "c0": sign*E*S}
    y1, y2 = H*S, H*c0
    ode = all((der(der(y, d), d) - (Q(1, 4) + sign*E*E)*y).zero() for y in (y1, y2))
    wr = (y1*der(y2, d) - y2*der(y1, d) - H*H*E*(sign*S*S - c0*c0)).zero()
    # y1^2 + y2^2 = H^2 (S^2 + c0^2). If S^2 + c0^2 is constant (it is 1 for sin, cos), this is e^{-x}, integrable at +infinity
    return ode, wr, der(S*S + c0*c0, d).zero()
o = solv(-1); check("solvable case 1: e^{-x/2} sin(e^x), e^{-x/2} cos(e^x) solve the equation, Wronskian -1, sum of squares e^{-x}", all(o))
o = solv(1); check("reflecting wall p^2 + e^{2x} + 1/4: solutions with sinh, cosh", o[0] and o[1])
control("both solutions at the reflecting wall are square integrable", o[2])

# 10. Solvable case 2, type I with a fluid clock: f'' = (nu^2-k^2) f, weight e^{s al}, al -> -infinity
def both(nu2, k_2, s):
    """both solutions exp(+-om al), om^2 = nu2-k_2, have a finite integral of e^{s al} f^2 at -infinity: s > 2 Re om"""
    om2 = nu2 - k_2
    return om2 < 0 or 4*om2 < s*s
ok = True
for w_ in (Q(-1), Q(0), Q(1, 3), Q(1, 2)):
    s = 3*(1 - w_)
    ok = ok and both((s/4)**2, Q(0), s) and both(Q(0), Q(0), s) and not both((s/2)**2, Q(0), s) and both((s/2)**2, Q(1, 100), s) and both(100*s*s, 100*s*s, s)
check("solvable case 2: fluids w = -1, 0, 1/3, 1/2; nu = s/4 and nu = 0 leave a choice, k large always does", ok)
control("isotropic model, nu = s/2: both solutions square integrable at the bang", both(Q(9, 4), Q(0), Q(3)))

# 11. Cartan matrices: finite, affine, indefinite
def det(m_): return m_[0][0] if len(m_) == 1 else sum((-1)**j*m_[0][j]*det([x[:j] + x[j+1:] for x in m_[1:]]) for j in range(len(m_)))
def pos(m_): return all(det([x[:i] for x in m_[:i]]) > 0 for i in range(1, len(m_)+1))
A2, A11, HY = [[2, -1], [-1, 2]], [[2, -2], [-2, 2]], [[2, -2, -2], [-2, 2, -2], [-2, -2, 2]]
check("A2 positive definite; affine A1: (1,1) in the kernel; hyperbolic matrix maps (1,1,1) to negative numbers",
      pos(A2) and [sum(x) for x in A11] == [0, 0] and all(sum(x) < 0 for x in HY))
control("the hyperbolic matrix is positive definite", pos(HY))

print()
if bad: print("RESULT FAILED: %d" % len(bad)); sys.exit(1)
print("RESULT ALL CHECKS PASSED")
