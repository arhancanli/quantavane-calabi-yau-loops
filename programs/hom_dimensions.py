"""Program 3: the numbers N = dim Hom^*(O, gO) of Theorem 15.

  part 1   N_k = dim Hom^*(O, (TL)^k O) = coefficient of t^k in prod(1 + t^w) / prod(1 - t^d), and the same with signs, which must be
           c_k = coefficient of t^k in prod(1 - t^w) / prod(1 - t^d) = (1-t)^4 / q(t);
  part 2   a direct check of the statement Hom^i(O, (TL)^k O) = Tor_{3-i}(C,C)_k for the first family and k = 1..5: the ranks of the
           maps in the degree k part of the bar complex of the polynomial ring C[x1,...,x4,y] with weights 1,1,1,1,2 (the
           equation has degree 6, so it does not matter for k <= 5), modulo the prime 2^31 - 1;
  part 3   the lower bounds for the last three families, with the ranks of the two maps for X_10.
Controls, where the test has to fail: without the equations of Y the signed numbers are not the c_k; for the quintic N_5 = 2, as for a
shift; for X_6 and X_10 the total N_d for the full turn b^d is 2; the map of part 3 restricted to the symmetric matrices has another rank.

Python 3.9 or newer, no packages.  Last line: RESULT ALL CHECKS PASSED
"""
from itertools import product

M = 13
P = 2 ** 31 - 1
FAMILIES = {   # weights, degrees, q(t) with constant term first
    'X_6': ((1, 1, 1, 1, 2), (6,), (1, 0, 1, 0, 1)),
    'X_6,6': ((1, 1, 2, 2, 3, 3), (6, 6), (1, -2, 3, -2, 1)),
    'X_4,6': ((1, 1, 1, 2, 2, 3), (4, 6), (1, -1, 2, -1, 1)),
    'X_3,4': ((1, 1, 1, 1, 1, 2), (3, 4), (1, 1, 2, 1, 1)),
    'X_10': ((1, 1, 1, 2, 5), (10,), (1, -1, 1, -1, 1)),
    'X_4,4': ((1, 1, 1, 1, 2, 2), (4, 4), (1, 0, 2, 0, 1)),
    'X_3,3': ((1, 1, 1, 1, 1, 1), (3, 3), (1, 2, 3, 2, 1)),
    'X_5': ((1, 1, 1, 1, 1), (5,), (1, 1, 1, 1, 1)),
    'X_2,12': ((1, 1, 1, 1, 4, 6), (2, 12), (1, 0, -1, 0, 1)),
}


def numbers(weights, degrees, sign):
    p = [1] + [0] * M
    for w in weights:
        p = [p[k] + (sign * p[k - w] if k >= w else 0) for k in range(M + 1)]
    for d in degrees:
        for k in range(d, M + 1):
            p[k] += p[k - d]
    return p


def rank(rows):
    """rank modulo P of a sparse matrix, rows = dictionaries column -> value"""
    pivots = {}
    for r in rows:
        r = {c: x % P for c, x in r.items() if x % P}
        while r:
            c = min(r)
            if c not in pivots:
                inv = pow(r[c], P - 2, P)
                pivots[c] = {d: x * inv % P for d, x in r.items()}
                break
            f = r[c]
            for d, x in pivots[c].items():
                y = (r.get(d, 0) - f * x) % P
                if y:
                    r[d] = y
                else:
                    r.pop(d, None)
    return len(pivots)


def monomials(weights, k):
    if not weights:
        return [()] if k == 0 else []
    return [(e,) + m for e in range(k // weights[0] + 1) for m in monomials(weights[1:], k - e * weights[0])]


def bar_homology(weights, k):
    """dim Tor_s(C,C)_k, s = 0..k+1, for the polynomial ring with these weights"""
    mono = {j: monomials(weights, j) for j in range(1, k + 1)}

    def compositions(n, s):
        if s == 0:
            return [()] if n == 0 else []
        return [(i,) + c for i in range(1, n + 1) for c in compositions(n - i, s - 1)]

    def basis(s):
        return [b for c in compositions(k, s) for b in product(*[mono[i] for i in c])]
    dims, ranks = [], [0]
    for s in range(k + 2):
        B = basis(s)
        dims.append(len(B))
        if s:
            rows = []
            for b in B:
                r = {}
                for i in range(s - 1):
                    m = tuple(x + y for x, y in zip(b[i], b[i + 1]))
                    key = b[:i] + (m,) + b[i + 2:]
                    r[key] = r.get(key, 0) + (-1) ** i
                rows.append(r)
            ranks.append(rank(rows))
    ranks.append(0)
    return [dims[s] - ranks[s] - ranks[s + 1] for s in range(k + 2)]


def tor_table(weights, degrees, k):
    """dim Tor_s(C,C)_k from the product formula with the variable s: prod(1 + s t^w) / prod(1 - s^2 t^d)"""
    p = {(0, 0): 1}
    for w in weights:
        q = dict(p)
        for (s, j), x in p.items():
            if j + w <= k:
                q[s + 1, j + w] = q.get((s + 1, j + w), 0) + x
        p = q
    for d in degrees:
        q = {}
        for (s, j), x in p.items():
            while j <= k:
                q[s, j] = q.get((s, j), 0) + x
                s, j = s + 2, j + d
        p = q
    return [p.get((s, k), 0) for s in range(k + 2)]


def x10_ranks():
    """V = C^3.  The multiplication V* x V x V -> V* x S^2 V on x with trace zero in the first two factors; returns its rank on trace-zero
    elements, and (control) on the trace-zero elements that are symmetric in the first two factors"""
    def rows(first):
        out = []
        for A in first:
            for z in range(3):
                r = {}
                for (i, j), x in A.items():
                    key = (i,) + tuple(sorted((j, z)))
                    r[key] = r.get(key, 0) + x
                out.append(r)
        return out
    diag = [{(0, 0): 1, (1, 1): -1}, {(1, 1): 1, (2, 2): -1}]
    traceless = diag + [{(i, j): 1} for i in range(3) for j in range(3) if i != j]
    symmetric = diag + [{(i, j): 1, (j, i): 1} for i in range(3) for j in range(i)]
    assert len(traceless) == 8 and len(symmetric) == 5
    return rank(rows(traceless)), rank(rows(symmetric))


def main():
    N = {}
    for name, (weights, degrees, q) in FAMILIES.items():
        N[name] = numbers(weights, degrees, 1)
        signed = numbers(weights, degrees, -1)
        top = [1, -4, 6, -4, 1] + [0] * M
        c = []
        for k in range(M + 1):
            c.append(top[k] - sum(q[i] * c[k - i] for i in range(1, 5) if k >= i))
        assert signed == c
        assert numbers(weights, (), -1) != c                                         # control: no equations
        print(f'{name}: N_1..N_12 = {N[name][1:13]}')
    assert (N['X_6'][3], N['X_6,6'][5], N['X_4,6'][6], N['X_3,4'][6]) == (8, 8, 16, 32)
    assert N['X_5'][5] == 2 and N['X_6'][6] == 2 and N['X_10'][10] == 2              # controls: full turns that are shifts
    assert (N['X_4,6'][12], N['X_3,4'][12], N['X_2,12'][12]) == (32, 64, 32)
    weights, degrees, _ = FAMILIES['X_6']
    for k in range(1, 6):
        h = bar_homology(weights, k)
        assert h == tor_table(weights, degrees, k) and sum(h) == N['X_6'][k]
        print(f'bar complex, X_6, degree {k}: dim Tor_s = {h}')
    n = N['X_3,3']
    assert (n[1], n[4], n[3]) == (6, 27, 22) and n[1] * n[4] - n[3] == 140
    m = N['X_4,4']
    assert (m[3], m[5], m[8]) == (12, 20, 32) and m[3] * m[5] - m[8] == 208
    r, control = x10_ranks()
    kernel, cokernel = 8 * 3 - r, 3 * 7 - r
    assert (r, kernel, cokernel) == (18, 6, 3) and control != r
    assert 3 * (kernel + cokernel) - 9 == 18
    print(f'X_3,3: N >= 140;  X_4,4: N >= 208;  X_10: rank {r}, kernel {kernel}, cokernel {cokernel}, N >= 18')
    print('RESULT ALL CHECKS PASSED')


if __name__ == '__main__':
    main()
