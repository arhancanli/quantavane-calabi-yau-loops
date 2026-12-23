"""Program 2: the seven identities again, from topological data only.

Written separately from program 1: no matrices, no exponents, no polynomials.  Input: the numbers kappa = h^3 and c2.h of the
smooth complete intersection Y.  A brane charge is a vector (x0, x1, x2, x3) of rational numbers, meaning x0 + x1 h + x2 h^2 + x3 h^3.

  chi(O, x) = integral of x (1 + c2/12)          Riemann-Roch
  T(x) = x - chi(O, x) O                         spherical twist, the conifold monodromy a
  L(x) = exp(h) x                                tensor product with O(1)
  b = T L

For each of the seven families of Theorem 3: the word w of Table 1 fixes four basis vectors, so it acts as 1 on all charges, and the
charges O and gO are independent with chi(O, gO) = 0.
For all 14 families: the order of b modulo sign, chi(O, O(k)) = number of sections of O(k) for 1 <= k <= 12 computed from the
degrees and weights of Y, and chi(O, b^k O) = -(coefficient of t^k in the inverse of the Hilbert series).
Controls, where the test has to fail: the word of one family with the numbers (kappa, c2.h) of at least ten of the 13 other families
(it can hold by accident where a power of b in the word is 1 or -1, and for the seven families of Theorem 10(a) only there); the numbers of the
right family with kappa replaced by kappa + 1; the loop [a, b a b^-1].

Python 3.9 or newer, no packages.  Last line: RESULT ALL CHECKS PASSED
"""
from fractions import Fraction as Q

# weights, degrees, kappa, c2.h, order of b modulo sign (0 = infinite), g as a string: b = b, B = b^-1, a = a, A = a^-1
DATA = [
    ('X_6', (1, 1, 1, 1, 2), (6,), 3, 42, 6, 'bbb'),
    ('X_6,6', (1, 1, 2, 2, 3, 3), (6, 6), 1, 22, 0, 'bbbbb'),
    ('X_4,6', (1, 1, 1, 2, 2, 3), (4, 6), 2, 32, 12, 'bbbbbb'),
    ('X_3,4', (1, 1, 1, 1, 1, 2), (3, 4), 6, 48, 12, 'bbbbbb'),
    ('X_10', (1, 1, 1, 2, 5), (10,), 1, 34, 5, 'BabbaB'),
    ('X_4,4', (1, 1, 1, 1, 2, 2), (4, 4), 4, 40, 0, 'bbbAbbbbb'),
    ('X_3,3', (1, 1, 1, 1, 1, 1), (3, 3), 9, 54, 0, 'Babbbb'),
    ('X_5', (1, 1, 1, 1, 1), (5,), 5, 50, 5, None),
    ('X_8', (1, 1, 1, 1, 4), (8,), 2, 44, 4, None),
    ('X_2,12', (1, 1, 1, 1, 4, 6), (2, 12), 1, 46, 6, None),
    ('X_2,2,2,2', (1,) * 8, (2, 2, 2, 2), 16, 64, 0, None),
    ('X_2,2,3', (1,) * 7, (2, 2, 3), 12, 60, 0, None),
    ('X_2,4', (1,) * 6, (2, 4), 8, 56, 0, None),
    ('X_2,6', (1, 1, 1, 1, 1, 3), (2, 6), 4, 52, 0, None),
]
O = (Q(1), Q(0), Q(0), Q(0))
BASIS = [tuple(Q(int(i == j)) for j in range(4)) for i in range(4)]


class Charges:
    def __init__(self, kappa, c2h):
        self.kappa, self.c2h = kappa, c2h

    def chi(self, x):
        return self.kappa * x[3] + Q(self.c2h, 12) * x[1]

    def step(self, letter, x):
        if letter == 'a':
            return (x[0] - self.chi(x),) + x[1:]
        if letter == 'A':
            return (x[0] + self.chi(x),) + x[1:]
        if letter == 'b':
            return self.step('a', self.twist(1, x))
        return self.twist(-1, self.step('A', x))

    @staticmethod
    def twist(k, x):
        return (x[0], x[1] + k * x[0], x[2] + k * x[1] + Q(k * k, 2) * x[0],
                x[3] + k * x[2] + Q(k * k, 2) * x[1] + Q(k ** 3, 6) * x[0])

    def word(self, letters, x):
        for s in reversed(letters):            # the letter on the right acts first
            x = self.step(s, x)
        return x


def inverse(letters):
    return letters[::-1].swapcase()


def loop(g):
    return 'a' + g + 'a' + inverse(g) + 'A' + g + 'A' + inverse(g)


def trivial(C, letters):
    return all(C.word(letters, x) == x for x in BASIS)


def expand(up, down, m):
    """product of (1 - t^d), d in up, divided by the product of (1 - t^w), w in down, up to t^m"""
    p = [1] + [0] * m
    for d in up:
        for k in range(m, d - 1, -1):
            p[k] -= p[k - d]
    for w in down:
        for k in range(w, m + 1):
            p[k] += p[k - w]
    return p


def main():
    done = 0
    for name, weights, degrees, kappa, c2h, n, g in DATA:
        C = Charges(kappa, c2h)
        hilbert, back = expand(degrees, weights, 12), expand(weights, degrees, 12)
        x = O
        for k in range(1, 13):
            assert C.chi(C.twist(k, O)) == hilbert[k]
            x = C.step('b', x)
            assert C.chi(x) == -back[k]
        order = next((k for k in range(1, 61) if all(C.word('b' * k, y) == y for y in BASIS)
                      or all(C.word('b' * k, y) == tuple(-z for z in y) for y in BASIS)), 0)
        assert order == n
        assert not trivial(C, loop('b'))                                     # control
        if g:
            gO = C.word(g, O)
            assert trivial(C, loop(g))
            assert C.chi(gO) == 0 and C.chi(C.word(inverse(g), O)) == 0
            assert any(gO[1:])                                               # O and gO are independent
            assert not trivial(Charges(kappa + 1, c2h), loop(g))            # control
            others = [d[0] for d in DATA if d[0] != name and trivial(Charges(d[3], d[4]), loop(g))]
            control = [d[0] for d in DATA if d[0] != name and d[0] not in others]
            assert len(control) >= 10                                        # control
            print(f'{name}: ({kappa},{c2h})  loop with g = {g} acts as 1 on all charges;  gO = {[str(z) for z in gO]};  same word trivial also for: {others or "no other family"}')
        else:
            wrong = [d[0] for d in DATA if d[6] and trivial(C, loop(d[6]))]
            runs = {d[0]: [len(r) for r in d[6].replace('A', 'a').lower().split('a')] for d in DATA if d[6]}
            assert all(n and any(r % n == 0 for r in runs[w]) for w in wrong)    # control: only if some power of b is 1 or -1 here
            print(f'control {name}: ({kappa},{c2h})  words of Table 1 that are trivial here: {wrong or "none"}')
        done += 1
    assert done == 14
    print('RESULT ALL CHECKS PASSED')


if __name__ == '__main__':
    main()
