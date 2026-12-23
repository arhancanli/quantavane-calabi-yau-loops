"""Program 1: the seven identities, with integer matrices.

Input: only the exponents of the 14 hypergeometric equations, as the characteristic polynomial q of the monodromy b at the
third point.  A and B are the companion matrices of f = (x-1)^4 and q, a = A^-1 B is the conifold monodromy and b = B.

For each of the seven families of Theorem 3:
  - a - 1 has rank one: a(x) = x + phi(x) v, with phi the last coordinate;
  - the numbers c_k = phi(b^k v) are the coefficients of (1-t)^4/q(t)  (Lemma 1), for -12 <= k <= 12;
  - phi(gv) = 0 and phi(g^-1 v) = 0 for the element g of Table 1, and v, gv are linearly independent;
  - the loop w = a . g a g^-1 . a^-1 . g a^-1 g^-1 is the identity matrix;
  - two permutations p, q with q^n = 1 for which the same word is not the identity: a second proof that w is not trivial in the
    group <a, b | b^n = 1>, here n is the order of b modulo sign (no condition on q if this order is infinite).
Controls, where the test has to fail:
  - each word with one exponent changed by 1 is not the identity;
  - a search over g = b^k, g = b^k a^j b^l and g = b^k a^j b^l a^i b^m (|k|, |l|, |m| <= 6, or <= 3 for the last form, |i|, |j| <= 3)
    finds orthogonal pairs v, gv in all seven families of Theorem 3 and none in the seven families of Theorem 10(a).

Python 3.9 or newer, no packages.  Last line: RESULT ALL CHECKS PASSED
"""
import random

# exponents, coefficients of q (constant term first), order of b modulo sign (0 = infinite), g = b^e0 a^e1 b^e2 ...
SEVEN = {
    'X_6 in P(1,1,1,1,2)':       ('1/6,1/3,2/3,5/6', (1, 0, 1, 0, 1), 6, (3,)),
    'X_6,6 in P(1,1,2,2,3,3)':   ('1/6,1/6,5/6,5/6', (1, -2, 3, -2, 1), 0, (5,)),
    'X_4,6 in P(1,1,1,2,2,3)':   ('1/6,1/4,3/4,5/6', (1, -1, 2, -1, 1), 12, (6,)),
    'X_3,4 in P(1,1,1,1,1,2)':   ('1/4,1/3,2/3,3/4', (1, 1, 2, 1, 1), 12, (6,)),
    'X_10 in P(1,1,1,2,5)':      ('1/10,3/10,7/10,9/10', (1, -1, 1, -1, 1), 5, (-1, 1, 2, 1, -1)),
    'X_4,4 in P(1,1,1,1,2,2)':   ('1/4,1/4,3/4,3/4', (1, 0, 2, 0, 1), 0, (3, -1, 5)),
    'X_3,3 in P^5':              ('1/3,1/3,2/3,2/3', (1, 2, 3, 2, 1), 0, (-1, 1, 4)),
}
OTHER = {
    'X_5 in P^4':                ('1/5,2/5,3/5,4/5', (1, 1, 1, 1, 1), 5),
    'X_8 in P(1,1,1,1,4)':       ('1/8,3/8,5/8,7/8', (1, 0, 0, 0, 1), 4),
    'X_2,12 in P(1,1,1,1,4,6)':  ('1/12,5/12,7/12,11/12', (1, 0, -1, 0, 1), 6),
    'X_2,2,2,2 in P^7':          ('1/2,1/2,1/2,1/2', (1, 4, 6, 4, 1), 0),
    'X_2,2,3 in P^6':            ('1/3,1/2,1/2,2/3', (1, 3, 4, 3, 1), 0),
    'X_2,4 in P^5':              ('1/4,1/2,1/2,3/4', (1, 2, 2, 2, 1), 0),
    'X_2,6 in P(1,1,1,1,1,3)':   ('1/6,1/2,1/2,5/6', (1, 1, 0, 1, 1), 0),
}
ONE = tuple(tuple(int(i == j) for j in range(4)) for i in range(4))


def mul(X, Y):
    return tuple(tuple(sum(X[i][k] * Y[k][j] for k in range(4)) for j in range(4)) for i in range(4))


def act(X, u):
    return tuple(sum(X[i][k] * u[k] for k in range(4)) for i in range(4))


def companion(p):
    """matrix of multiplication by x on Z[x]/(p) in the basis 1, x, x^2, x^3, and its inverse; p[0] = p[4] = 1"""
    X = tuple(tuple((1 if i == j + 1 else 0) if j < 3 else -p[i] for j in range(4)) for i in range(4))
    # x^-1 = -(p1 + p2 x + p3 x^2 + x^3)
    Y = tuple(tuple(-p[i + 1] if j == 0 else (1 if i == j - 1 else 0) for j in range(4)) for i in range(4))
    assert mul(X, Y) == ONE
    return X, Y


def power(X, Xinv, k):
    R = ONE
    for _ in range(abs(k)):
        R = mul(R, X if k > 0 else Xinv)
    return R


def series(p, m):
    """coefficients of (1-t)^4/p(t) up to t^m"""
    top = [1, -4, 6, -4, 1] + [0] * m
    c = []
    for k in range(m + 1):
        c.append(top[k] - sum(p[i] * c[k - i] for i in range(1, 5) if k >= i))
    return c


class Family:
    def __init__(self, p):
        A, Ai = companion((1, -4, 6, -4, 1))
        self.b, self.bi = companion(p)
        self.a, self.ai = mul(Ai, self.b), mul(self.bi, A)
        assert mul(self.a, self.ai) == ONE
        self.v = tuple(self.a[i][3] - ONE[i][3] for i in range(4))
        assert all(self.a[i][j] - ONE[i][j] == (self.v[i] if j == 3 else 0) for i in range(4) for j in range(4))
        assert self.v[3] == 0 and any(self.v)
        self.c = {k: act(power(self.b, self.bi, k), self.v)[3] for k in range(-12, 13)}
        s = series(p, 12)
        assert all(self.c[k] == s[k] and self.c[-k] == -s[k] for k in range(1, 13)), 'Lemma 1'

    def element(self, e):
        G, H = ONE, ONE
        for i, k in enumerate(e):
            G = mul(G, power(self.b, self.bi, k) if i % 2 == 0 else power(self.a, self.ai, k))
            H = mul(power(self.b, self.bi, -k) if i % 2 == 0 else power(self.a, self.ai, -k), H)
        assert mul(G, H) == ONE
        return G, H

    def loop(self, e):
        G, H = self.element(e)
        g_a_ginv, g_ai_ginv = mul(mul(G, self.a), H), mul(mul(G, self.ai), H)
        return mul(mul(self.a, g_a_ginv), mul(self.ai, g_ai_ginv))

    def order_modulo_sign(self):
        minus = tuple(tuple(-x for x in r) for r in ONE)
        X = ONE
        for k in range(1, 61):
            X = mul(X, self.b)
            if X in (ONE, minus):
                return k
        return 0


def independent(u, w):
    return any(u[i] * w[j] != u[j] * w[i] for i in range(4) for j in range(4))


def syllables(e):
    g = [('b' if i % 2 == 0 else 'a', k) for i, k in enumerate(e)]
    h = [(s, -k) for s, k in reversed(g)]
    return [('a', 1)] + g + [('a', 1)] + h + [('a', -1)] + g + [('a', -1)] + h


def permutation_witness(e, n, rng):
    """p, q in a symmetric group with q^n = 1 (if n > 0) on which the word w is not the identity"""
    def compose(p, q): return tuple(p[i] for i in q)

    def inverse(p):
        r = [0] * len(p)
        for i, x in enumerate(p):
            r[x] = i
        return tuple(r)

    def pw(p, k):
        r = tuple(range(len(p)))
        for _ in range(abs(k)):
            r = compose(r, p if k > 0 else inverse(p))
        return r
    for m in range(3, 14):
        for _ in range(40):
            p = list(range(m)); rng.shuffle(p)
            idx = list(range(m)); rng.shuffle(idx)
            q, i = list(range(m)), 0
            while i < m:                                    # cycles whose lengths divide n
                d = rng.choice([d for d in range(1, m - i + 1) if n == 0 or n % d == 0])
                for t in range(d):
                    q[idx[i + t]] = idx[i + (t + 1) % d]
                i += d
            p, q = tuple(p), tuple(q)
            assert n == 0 or pw(q, n) == tuple(range(m))
            r = tuple(range(m))
            for s, k in syllables(e):
                r = compose(r, pw(p if s == 'a' else q, k))
            if r != tuple(range(m)):
                return m
    raise AssertionError('no witness found')


def search(F, n):
    """number of g in the box with phi(gv) = 0, powers of b non-trivial modulo n"""
    c, js = F.c, [j for j in range(-3, 4) if j]
    ks = [k for k in range(-6, 7) if k and (n == 0 or k % n)]
    hits = sum(c[k] == 0 for k in ks)
    hits += sum(c[k + l] + j * c[k] * c[l] == 0 for k in ks for l in ks for j in js)
    short = [k for k in ks if abs(k) <= 3]
    for l in short:
        for m in short:
            for i in js:
                q = c[l + m] + i * c[m] * c[l]                       # phi(b^l a^i b^m v)
                for k in short:
                    r = c[k + l + m] + i * c[m] * c[k + l]           # phi(b^k b^l a^i b^m v)
                    hits += sum(r + j * q * c[k] == 0 for j in js)
    return hits


def main():
    rng = random.Random(1)
    done = 0
    for name, (exponents, p, n, e) in SEVEN.items():
        F = Family(p)
        assert F.order_modulo_sign() == n
        G, H = F.element(e)
        gv = act(G, F.v)
        assert gv[3] == 0 and act(H, F.v)[3] == 0 and independent(F.v, gv)
        assert all(k and (n == 0 or k % n) for i, k in enumerate(e) if i % 2 == 0)
        assert F.loop(e) == ONE
        changed = [e[:i] + (e[i] + s,) + e[i + 1:] for i in range(len(e)) for s in (1, -1) if e[i] + s]
        bad = [x for x in changed if act(F.element(x)[0], F.v)[3] != 0]
        assert bad and all(F.loop(x) != ONE for x in bad)   # control
        m = permutation_witness(e, n, rng)
        hits = search(F, n)
        assert hits > 0
        print(f'{name}  ({exponents})  n = {n or "infinite"}  g = {e}')
        print(f'   c_1..c_9 = {[F.c[k] for k in range(1, 10)]}  v = {F.v}  gv = {gv}  phi(b gv) = {act(F.b, gv)[3]}')
        print(f'   w = 1; {len(bad)} changed words are not 1; w is not trivial on permutations of {m} points; search: {hits} pairs')
        done += 1
    for name, (exponents, p, n) in OTHER.items():
        F = Family(p)
        assert F.order_modulo_sign() == n
        hits = search(F, n)
        assert hits == 0
        assert all(F.loop(e) != ONE for e in ((1,), (3,), (5,), (-1, 1, 4), (3, -1, 5)) if n == 0 or all(k % n for k in e[::2]))
        print(f'control {name}  ({exponents})  n = {n or "infinite"}: no pair found')
        done += 1
    assert done == 14
    print('RESULT ALL CHECKS PASSED')


if __name__ == '__main__':
    main()
