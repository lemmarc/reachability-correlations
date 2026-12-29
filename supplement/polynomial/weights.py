"""2026-12-23 UTC. Exact EGF elimination for directed path failure weights."""
from math import comb
from flint import fmpz_poly as Poly

def require(ok, detail):
    if not ok:
        raise ArithmeticError(detail)

def at_odds(a, m):
    """(1+t)^m a(1/(1+t)), t = p/[2(1-p)]."""
    require(a.degree() <= m, "polynomial overflow")
    return Poly([a[j] for j in range(m, -1, -1)])(Poly([1, 1]))

def egf(a, b, i, start=0):
    """Coefficient of w^i/i! in a*b, omitting terms with a index < start."""
    return sum((comb(i, j) * (a[j] * b[i-j]) for j in range(start, i+1)), Poly())

def rows(N):
    """Yield n,F,G with absence 1, arc t and free 1+2t."""
    # During the EGF computation r marks absence, either arc has weight 1-r.
    K = Poly([2, -1])
    A, B, D, C, S, F, E, W = [Poly([1])], [Poly([1])], [], [], [Poly()], [], [], []
    for n in range(1,N+1):
        m = comb(n,2)
        A.append(K**m)
        B.append(-egf(A,B,n,1))
        D.append(egf(A[1:],B,n-1))
        # S solves the triangular system from pointing the core.
        s = -B[n]
        for c in range(1,n):
            s -= comb(n-1,c-1) * (S[c]*B[n-c]).left_shift(c*(n-c))
        S.append(s)
        if n >= 2:
            F.append(egf(D,A[1:],n-2))
        if n >= 3:
            k = n-3
            C.append(egf(A,A,k))
            E.append(egf(B,D[1:],k))
            w = Poly()
            for c in range(1,k+2):
                w += comb(k,c-1) * (S[c]*E[k+1-c]).left_shift(c*(n-c))
            W.append(w)
            g = egf(D,F,k) + egf(C,W,k)
            yield n, at_odds(F[n-2],m), at_odds(g,m)

def numerators(n, f, g):
    """Return D and H with denominators (1+2t)^(2m) and (1+2t)^(2m+1)."""
    T = Poly([1,2])
    U = Poly([1,1])
    m = comb(n,2)
    left, right = T**m * g, f*f
    return left-right, 4*U*left - 3*T*right
