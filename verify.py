#!/usr/bin/env python3
"""Finite checks for the paper on cusp forms in finite covers and unitary bundles.

Rational arithmetic and finite fields are used for the exact examples.
The gamma and threshold tests use floating point without interval bounds.
The permutation, radiation and angle tests use exact arithmetic. The
positive radiation examples are finite pencils. No surface spectrum is
computed, and the deck examples test a genuine obstruction to coupling.
"""
import cmath
from fractions import Fraction as F
from itertools import product
from math import comb, cos, cosh, exp, factorial, isqrt, pi, prod, sin, sqrt


def check(condition, message):
    if not condition:
        raise AssertionError(message)


def rising(a, n):
    return prod(a + j for j in range(n))


def derivatives():
    # y=1, removing (i*kappa)^r in the two series of section 7.
    count = 0
    for s in (F(1, 2), F(2, 3), F(7, 6), F(2), F(17, 4)):
        poly = [F(1)]
        for r in range(19):
            lhs = [a / (factorial(r) * rising(2*s, r)) for a in poly]
            rhs = [F(0)] * (r + 1)
            for h in range(r//2 + 1):
                rhs[r-2*h] = F((-1)**(r-h), factorial(r-2*h)*4**h*factorial(h))
                rhs[r-2*h] /= rising(s + F(1, 2), h)
            check(lhs == rhs, ("Fourier derivative", s, r))
            if r:
                integral = sum((-1)**a*comb(r-1, a)/(2*s+a) for a in range(r))
                check(integral / factorial(r-1) == 1/rising(2*s, r),
                      ("beta integral", s, r))
            nxt = [F(0)] * (r + 2)
            for a, val in enumerate(poly):
                if a:
                    nxt[a-1] += a*val
                nxt[a+1] += (a-2*(s+r))*val
            poly = nxt
            count += 1
    print("PASS  Fourier derivative and beta coefficients, %d orders/parameters" % count)


def rotation_and_labels():
    # Exact coefficient cancellation for B^b=I in the group algebra.
    for b in range(1, 129):
        coeff = [F(0)] * b
        for a in range(1, b+1):
            term = F(1, 2) - F(a, b)
            coeff[a % b] += term
            coeff[-a % b] += term
        check(coeff == [-1] + [0]*(b-1), ("paired zeta value", b))

    # Lower-left polynomial in C of V^j1 U^a1 ... V^jb.
    count = 0
    for n in range(1, 5):
        for word in product((-2, -1, 1, 2), repeat=2*n-1):
            c, d = [0]*(n+1), [1] + [0]*n
            for i, v in enumerate(word):
                if i % 2:
                    d = [x + v*y for x, y in zip(d, c)]
                else:
                    c = [0] + [x-v*y for x, y in zip(c[1:], d)]
            check(c[n] == (-1)**n * prod(word), ("leading power", word, c))
            v4 = sum(x * 4**j for j, x in enumerate(c))
            d4 = sum(x * 4**j for j, x in enumerate(d))
            check(v4 and v4 % 4 == 0 and d4 % 4 == 1, ("pant labels", word))
            count += 1

    # A signed frequency is pi*n. The cosines in section 8 have exact zeros.
    for n in range(1, 513):
        if n % 2:
            first = 1
        elif n % 4:
            first = 2
        else:
            first = 4
        check((n+first) % 4 != 2 or (n-first) % 4 != 2,
              ("sine-to-sine cancellation", n, first))
    print("PASS  paired cyclic sums through order 128, %d words, 512 harmonics" % count)


# A field with all the j-th roots of unity for j = 1,...,10.
P = 2521


def inv(x):
    return pow(x % P, -1, P)


def series_product(x, y):
    n = len(x)
    return [sum(x[i]*y[k-i] for i in range(k+1)) % P for k in range(n)]


def ordered_weights():
    # beta = sqrt(2)-1. Use rationally independent weights beta and
    # (1-2*beta)/2. Express actual rates as pairs in the basis 1, beta.
    # The two progressions n+beta and n+1-beta leave gaps in total degree.
    # 1 < sqrt(2) < 3/2, so both weights are positive.
    prev = (0, 0)
    sums = {}
    for n in range(32):
        for sign in (1, -1):
            a, b = 2*n+1, 2*n+1-sign
            value = F(b, 2), a-b
            check(value == (n + (1-sign)//2, sign), "irrational rate")
            check(a >= prev[0] and b >= prev[1] and a+b > sum(prev),
                  "frequency order")
            check((a+b) % 2 == 1, "occupied degree")
            prev = a, b
            sums[prev] = value
    # Equal physical rates must be grouped before specializing the variables.
    products = {}
    for (a, b), (x, y) in sums.items():
        for (c, d), (u, v) in sums.items():
            weight = a+c, b+d
            check(products.setdefault((x+u, y+v), weight) == weight,
                  "inconsistent product weight")
    check(len(products) < len(sums)**2 // 2, "missing collisions")
    print("PASS  64 shifted frequencies and 4096 products, exact quadratic coordinates")


def repetition_coefficients():
    # Extract [L] [r^j] D(r^m)^L from the values at L=0,...,j.
    # Interpolation at zero has weights (-1)^(l-1) binom(j,l)/l for l>0.
    # The L=0 value vanishes in every positive degree.
    total = 0
    for alpha in (3, 29, 117):
        beta = inv(alpha)
        for m in (1, 3, 4, 7, 9, 12):
            step = [1] + [0]*12
            for h in range(1, 12//m+1):
                step[h*m] = (beta-alpha)*pow(beta, h-1, P) % P
            powers = [[1]+[0]*12]
            for _ in range(12):
                powers.append(series_product(step, powers[-1]))
            for j in range(1, 13):
                got = sum((-1)**(l-1)*comb(j, l)*inv(l)*powers[l][j]
                          for l in range(1, j+1)) % P
                h = j//m
                want = 0 if j % m else (pow(beta, h, P)-pow(alpha, h, P))*inv(h) % P
                check(got == want, ("linear repetition coefficient", m, j))
                if j == m:
                    check(got != 0, "vanishing diagonal")
                total += 1
    print("PASS  %d linear repetition coefficients on sparse indices" % total)


def switches():
    check(all(P % d for d in range(2, isqrt(P)+1)), "field primality")
    g = next(a for a in range(2, P) if
             all(pow(a, (P-1)//p, P) != 1 for p in (2, 3, 5, 7)))
    count = 0
    for exponent in (1, 7, 83, 139):
        alpha = pow(g, exponent, P)
        beta = inv(alpha)
        for j in range(1, 11):
            root = pow(g, (P-1)//j, P)
            check(len({pow(root, a, P) for a in range(j)}) == j, "primitive root")
            for m in range(1, 16):
                deg = 2*j
                coeff = [1] + [0]*deg
                # Multiply D((root^a w)^m) explicitly, without logarithms.
                for a in range(j):
                    f = [1] + [0]*deg
                    for h in range(1, deg//m+1):
                        f[h*m] = ((beta-alpha)*pow(beta, h-1, P)
                                  * pow(root, a*m*h, P)) % P
                    coeff = series_product(coeff, f)
                for n in range(1, deg+1):
                    if n % j:
                        check(coeff[n] == 0, ("root sum", exponent, j, m, n))

                def log_coeff(n):
                    if n % m:
                        return 0
                    h = n//m
                    return j * (pow(beta, h, P)-pow(alpha, h, P))*inv(h) % P

                diag = log_coeff(j)
                check(coeff[j] == diag, ("divisor coefficient", j, m))
                check(coeff[2*j] == (log_coeff(2*j) + diag*diag*inv(2)) % P,
                      ("second grouped coefficient", j, m))
                if m == j:
                    check(diag != 0, "zero diagonal")
                if m > j:
                    check(diag == 0, "nontriangular")
                count += 1
    print("PASS  sector-switch products in F_%d, %d first and second coefficients"
          % (P, count))


def field_identity(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def field_product(a, b):
    cols = list(zip(*b))
    check(len(a[0]) == len(b), "matrix shapes")
    return [[sum(u*v for u, v in zip(row, col)) % P for col in cols] for row in a]


def lin(*pairs):
    return [[sum(c*a[i][j] for c, a in pairs) % P
             for j in range(len(pairs[0][1][0]))] for i in range(len(pairs[0][1]))]


def invert_det(a):
    n = len(a)
    rows = [x[:] + y for x, y in zip(a, field_identity(n))]
    det = 1
    for i in range(n):
        pivot = next((r for r in range(i, n) if rows[r][i] % P), None)
        if pivot is None:
            return None, 0
        if pivot != i:
            rows[i], rows[pivot] = rows[pivot], rows[i]
            det *= -1
        d = rows[i][i]
        det = det*d % P
        z = inv(d)
        rows[i] = [u*z % P for u in rows[i]]
        for r in range(n):
            if r != i:
                a0 = rows[r][i]
                rows[r] = [(u-a0*v) % P for u, v in zip(rows[r], rows[i])]
    return [x[n:] for x in rows], det % P


def block(a, i, j):
    n = len(a)//2
    return [row[n*j:n*(j+1)] for row in a[n*i:n*(i+1)]]


def mix(a, z):
    # The two sides of (31), the left computed as four matrix factors.
    n = len(a)//2
    r = [[0]*(2*n) for _ in range(2*n)]
    for i in range(n):
        r[i][i+n], r[i+n][i] = inv(z), z
    cosine = [row + row for row in field_identity(n)]
    sine = field_identity(n) + lin((-1, field_identity(n)))
    lhs = field_product(cosine, field_product(r, field_product(a, field_product(r, sine))))
    rhs = lin((1, block(a, 1, 1)), (-1, block(a, 0, 0)),
              (z*z, block(a, 0, 1)), (-inv(z*z), block(a, 1, 0)))
    check(lhs == rhs, ("return identity", n, z))
    return lhs


def matrix_checks():
    # Deliberately allow singular diagonal blocks and multiplicities.
    count = 0
    for n in range(1, 6):
        identity = field_identity(2*n)
        check(mix(identity, 13) == [[0]*n for _ in range(n)], "blind identity")
        for h in (0, 3, 11):
            a = [[0]*(2*n) for _ in range(2*n)]
            for i in range(n):
                for j in range(n):
                    a[i][j] = h*(i+1)*(j+1)
                    a[n+i][n+j] = h*(i-j)**2
                    a[i][n+j] = (2+h*i if i == j else h*(j+1) if i < j else 0)
                    a[n+j][i] = a[i][n+j]
            for t in (0, 1, 5, 91, 374):
                resolvent, det = invert_det(lin((1, identity), (-t, a)))
                if not det:
                    continue
                eff = field_product(resolvent, a)
                check(lin((1, a), (t, field_product(a, eff))) == eff,
                      ("trace resolvent", n, h, t))
                top = invert_det(block(eff, 0, 1))[1]
                check(top and invert_det(block(eff, 1, 0))[1], "lost sign rank")
                # z^(2n) det(rhs) has degree <= 4n, with top coefficient det(A_+-).
                vals = [pow(z, 2*n, P)*invert_det(mix(eff, z))[1] % P
                        for z in range(1, 4*n+2)]
                check(any(vals), "invisible matrix at too many phases")
                while len(vals) > 1:
                    vals = [(y-x) % P for x, y in zip(vals, vals[1:])]
                check(vals[0] == factorial(4*n)*top % P, ("extreme determinant", n, t))
                count += 1
    print("PASS  %d matrix returns and extreme coefficients, fiber sizes 1 through 5" % count)


def covering_checks():
    v4 = [(1, 0), (0, 1), (1, 1), (1, 0), (1, 0)]
    check(all(any(v) for v in v4) and all(sum(v) % 2 == 0 for v in zip(*v4)),
          "Klein four peripheral relation")
    for a, b in product(range(2), repeat=2):
        check(any((a*x+b*y) % 2 == 0 for x, y in v4), "missing Klein character")
    for p in range(2, 101):
        check(sum([1]*p) % p == 0 and 1 % p, "cyclic monodromy")
        d = 3 if p % 2 else 2
        images = [1]*3 + [1, -1]*((p-3)//2) if p % 2 else [1]*p
        check(len(images) == p and sum(images) % d == 0 and
              all(x % d for x in images), "low-degree cyclic monodromy")

    # S3 acts on the three letters. Its three-cycle fixes just the
    # diagonal line, disjoint from the sum-zero plane in characteristic zero.
    def compose(a, b):
        return tuple(a[j] for j in b)

    a, b, unit = (1, 0, 2), (0, 2, 1), (0, 1, 2)
    ab, ba = compose(a, b), compose(b, a)
    comm = compose(ab, ab)
    check(len({unit, a, b, ab, ba, compose(ab, a)}) == 6, "generation of S3")
    check(compose(a, a) == compose(b, b) == unit, "involutions")
    check(compose(comm, ab) == unit and len({0, ab[0], comm[0]}) == 3,
          "transitive peripheral cycle")
    # Represent Gaussian integers by 2 x 2 blocks. Matrix operations below
    # are exact modulo P. All generator and commutator entries lift to
    # 0 or +/-1.
    def qi(a, b):
        return ((a, -b), (b, a))

    def gauss2(a, b, c, d):
        return [list(u+v) for x, y in ((a, b), (c, d)) for u, v in zip(x, y)]

    zero, one, neg = qi(0, 0), qi(1, 0), qi(-1, 0)
    i = gauss2(qi(0, 1), zero, zero, qi(0, -1))
    j = gauss2(zero, one, neg, zero)
    center = lin((-1, field_identity(4)))
    check(field_product(i, i) == field_product(j, j) == center, "squares of quaternion units")
    comm = field_product(field_product(i, j),
                         field_product(invert_det(i)[0], invert_det(j)[0]))
    check(comm == center and field_product(comm, center) == field_identity(4),
          "peripheral relation")
    check(invert_det(lin((1, center), (-1, field_identity(4))))[1], "peripheral fixed vector")
    print("PASS  Klein four, cyclic, symmetric and quaternion examples")


def plane_checks():
    def multiply(x, y):
        a, b, c, d = x
        e, f, g, h = y
        return a*e+b*g, a*f+b*h, c*e+d*g, c*f+d*h

    def inverse(x):
        a, b, c, d = x
        check(a*d-b*c == 1, "unimodular representative")
        return d, -b, -c, a

    u, v = (1, 1, 0, 1), (1, 0, -4, 1)
    half = (1, F(1, 2), 0, 1)
    conj = multiply(multiply(half, v), inverse(half))
    check(conj == tuple(-a for a in inverse(multiply(u, v))), "half-turn")
    vv, vuv = multiply(v, v), multiply(multiply(v, u), v)
    residues = []
    for a, b, c, d in (vv, inverse(vv), vuv, inverse(vuv)):
        check(abs(c) == 8 and a == d, "label eight")
        residues.append(a*(c//8) % 8)
    check(sorted(residues) == [1, 3, 5, 7], "label-eight classes")
    # The diagonal phases at pi are eighth roots, paired by negation.
    check(sorted((j+4) % 8 for j in residues) == sorted(residues), "phase sum")
    check(multiply(multiply((0, 1, 1, 0), (1, 0, 0, -1)), (0, 1, 1, 0))
          == (-1, 0, 0, 1), "exchanged lines")
    for n in range(2, 514):
        m = 2 if n % 2 else 1
        check(m < n and (n+m) % 2 and (n-m) % 2, "lower odd response")
    for n in range(-256, 257):
        m = -1 if n % 2 else 0
        check((n-m) % 2 == 0 and (m == n or abs(3*m+1) < abs(3*n+1)),
              "first exchange frequency at beta=1/3")
    print("PASS  half-turn, label eight, 512 reflection and 513 rotation indices")


def gamma(z):
    # Lanczos evaluation with g=7 for a floating-point comparison.
    a = (0.99999999999980993, 676.5203681218851, -1259.1392167224028,
         771.32342877765313, -176.61502916214059, 12.507343278686905,
         -0.13857109526572012, 9.9843695780195716e-6, 1.5056327351493116e-7)
    if z.real < 0.5:
        return pi / (cmath.sin(pi*z) * gamma(1-z))
    z -= 1
    w = z + 7.5
    return ((2*pi)**0.5*w**(z+0.5)*cmath.exp(-w)
            * (a[0] + sum(a[i]/(z+i) for i in range(1, len(a)))))


def gamma_diagnostic():
    err = 0.0
    cases = 0
    for s, ell, freq in product((0.5, 0.501, 0.76, 1, 1.14, 0.5+0.7j, 0.5+1.6j),
                                (0.37, 0.91), (0.17, 0.83, 1.33)):
        y = freq/ell
        x = cmath.exp(-pi*y)
        alpha = cmath.exp(1j*pi*s)
        factor = -gamma(1.5-s)/gamma(0.5+s)
        up = factor*(ell/(2j))**(2*s-1)*gamma(s+1j*y)/gamma(1-s+1j*y)
        down = factor*(ell/(-2j))**(2*s-1)*gamma(s-1j*y)/gamma(1-s-1j*y)
        jump = (1-alpha**2*x*x)/(1-alpha**(-2)*x*x)
        err = max(err, abs(down/up-jump)/(1+abs(jump)))
        for parity in (0, 1):
            direct = factor*ell**(2*s-1)
            for sign in (-1, 1):
                direct *= (gamma((s+parity+sign*1j*y)/2)
                           / gamma((1-s+parity+sign*1j*y)/2))
            z = (-1)**parity*x
            for got in (up*(1+alpha*z)/(1-z/alpha), down*(1+z/alpha)/(1-alpha*z)):
                err = max(err, abs(got-direct)/(1+abs(direct)))
            cases += 1
    check(err < 2e-11, ("gamma comparison", err))
    print("PASS  floating-point gamma diagnostic, %d parities, max scaled error %.3g"
          % (cases, err))


def threshold_diagnostic():
    # Compare the slopes from the regular-power series to an independent
    # quadrature of sqrt(Y) K_0(kY), on both sides of the divided exponent.
    def regular(z, k, y):
        return y**z * sum((k*y/2)**(2*r)/(factorial(r)*rising(z+0.5, r))
                          for r in range(22))

    worst = 0.0
    for k, y in ((0.2, 1.0), (0.6, 2.0), (1.0, 2.1)):
        step = 0.01
        d0 = sqrt(y)*step*(exp(-k*y)/2 + sum(exp(-k*y*cosh(j*step))
                                             for j in range(1, 1501)))
        for h in (-1e-5, 1e-5):
            s = 0.5 + h
            b = -(k/2)**(2*h)*gamma(1-h)/gamma(1+h)
            denom = regular(1-s, k, y) + b*regular(s, k, y)
            derivative = 2*h*b/denom**2
            switch = derivative * (-2j*sin(2*pi*s))
            crossing = derivative * (2*cos(pi*s))
            worst = max(worst, abs(switch*d0**2/(-2j*pi)-1),
                        abs(crossing*d0**2/pi-1))
    check(worst < 2e-7, ("limiting slope comparison", worst))
    print("PASS  floating-point threshold slopes, max relative discrepancy %.3g" % worst)


# Row-major matrices over the rationals. Represent complex matrices by
# their real action on (Re v, Im v), so transpose is Hermitian adjoint.
def matrix(rows):
    return tuple(tuple(row) for row in rows)


def fill(n, m, entry):
    return matrix([entry(i, j) for j in range(m)] for i in range(n))


def eye(n):
    return fill(n, n, lambda i, j: int(i == j))


def transpose(a):
    return tuple(zip(*a))


def scale(t, a):
    return matrix([t * x for x in row] for row in a)


def add(a, b, sign=1):
    check((len(a), len(a[0])) == (len(b), len(b[0])), "addition dimensions")
    return fill(len(a), len(a[0]), lambda i, j: a[i][j] + sign * b[i][j])


def subtract(a, b):
    return add(a, b, -1)


def mul(a, *others):
    for b in others:
        check(len(a[0]) == len(b), "multiplication dimensions")
        cols = transpose(b)
        a = matrix([sum(x * y for x, y in zip(row, col)) for col in cols]
                   for row in a)
    return a


def trace(a):
    return sum(row[i] for i, row in enumerate(a))


def elimination(a):
    """Return rank and (for square matrices) determinant by exact elimination."""
    rows = [list(map(F, row)) for row in a]
    m, n = len(rows), len(rows[0])
    pivots, det = 0, F(1)
    for j in range(n):
        p = next((i for i in range(pivots, m) if rows[i][j]), None)
        if p is None:
            continue
        if p != pivots:
            rows[pivots], rows[p] = rows[p], rows[pivots]
            det = -det
        d = rows[pivots][j]
        det *= d
        for i in range(pivots + 1, m):
            if rows[i][j]:
                c = rows[i][j] / d
                for k in range(j, n):
                    rows[i][k] -= c * rows[pivots][k]
        pivots += 1
    return pivots, (det if pivots == n else F(0)) if m == n else None


def rank(a):
    return elimination(a)[0]


def det(a):
    d = elimination(a)[1]
    check(d is not None, "square determinant")
    return d


def operator_rank(n, action):
    """Rank of a linear map on the n by n matrix space."""
    rows = []
    for k in range(n * n):
        unit = fill(n, n, lambda i, j: int(n * i + j == k))
        rows.append(tuple(x for row in action(unit) for x in row))
    return rank(rows)


def complex_block(re, im=None):
    if im is None:
        im = scale(0, re)
    return (tuple(a + tuple(-x for x in b) for a, b in zip(re, im))
            + tuple(b + a for a, b in zip(re, im)))


def cyclic(n, shift=1):
    return tuple((i + shift) % n for i in range(n))


def compose(*perms):
    p = tuple(range(len(perms[0])))
    for q in perms:
        p = tuple(p[j] for j in q)
    return p


def inverse(p):
    return tuple(p.index(i) for i in range(len(p)))


def commutator(a, b):
    return compose(a, b, inverse(a), inverse(b))


def relation(handles, cusps):
    terms = [commutator(a, b) for a, b in handles] + list(cusps)
    check(compose(*terms) == cyclic(len(terms[0]), 0), "surface relation")


def cycles(p):
    remaining, result = set(range(len(p))), []
    while remaining:
        i = min(remaining)
        cycle = []
        while i in remaining:
            remaining.remove(i)
            cycle.append(i)
            i = p[i]
        check(i == cycle[0], "cycle closes")
        result.append(tuple(cycle))
    return tuple(result)


def permutation_matrix(p):
    return fill(len(p), len(p), lambda i, j: int(p[j] == i))


def reduced(p):
    """Action on the sum-zero basis e_j - e_last."""
    n = len(p) - 1
    return fill(n, n, lambda i, j: int(p[j] == i) - int(p[n] == i))


def check_one_cusp():
    a, b = (1, 0, 2), (0, 2, 1)
    c = inverse(commutator(a, b))
    ident = cyclic(3, 0)
    relation([(a, b), (ident, ident)], [c])
    check(len(cycles(c)) == 1, "single lifted cusp in degree three")
    check(det(subtract(eye(2), reduced(c))) == 3, "no peripheral fixed line")
    ra, rb = reduced(a), reduced(b)
    constrained = operator_rank(
        2, lambda x: (subtract(mul(ra, x), mul(x, ra))
                      + subtract(mul(rb, x), mul(x, rb))))
    check(4 - constrained == 1, "scalar commutant of the sum-zero plane")

    # A monomial matrix sends e_j to root^phase e_index. All phases
    # are exponents modulo r. This tests the nonidentity on the Haar space.
    for r in range(2, 13):
        def multiply(left, right):
            return tuple((left[i][0], (left[i][1] + k) % r) for i, k in right)

        def clock(power):
            return tuple((j, j * power % r) for j in range(r))

        def shift(power):
            return tuple(((j + power) % r, 0) for j in range(r))

        comm = multiply(multiply(clock(1), shift(1)),
                        multiply(clock(-1), shift(-1)))
        check(comm == tuple((j, 1) for j in range(r)), "clock commutator")
        cusp = tuple((j, (-1) % r) for j in range(r))
        check(multiply(comm, cusp) == clock(0), "clock surface relation")
        check(all(k != 0 for _, k in cusp), "no clock-shift channel")
        check(len(set(k for _, k in clock(1))) == r, "distinct clock lines")
        check(len(cycles(tuple(i for i, _ in shift(1)))) == 1, "transitive shift")
    print("PASS  one-cusp S3 plane and clock/shift ranks 2 through 12")


def check_tower():
    for degree, expected_g, expected_p in [(2, 1, 2), (4, 1, 4)]:
        a, b = cyclic(degree), cyclic(degree, 0)
        c = inverse(commutator(a, b))
        relation([(a, b)], [c])
        p = len(cycles(c))
        check(c == b and p == expected_p, "tower unramified after filling")
        check(2 * expected_g - 2 + p == degree, "tower Euler characteristic")
        check(len(cycles(a)) == 1, "tower connected")
    check(all(cyclic(4)[j] % 2 == cyclic(2)[j % 2] for j in range(4)),
          "projection from four sheets to two")
    print("PASS  unramified tower (1,1) to (1,2) to (1,4), topology only")


def check_one_channel():
    """S4 on the sum-zero space. The base involution reverses both generators."""
    a, b, lift = (1, 0, 2, 3), (0, 2, 3, 1), (0, 1, 3, 2)
    c = inverse(commutator(a, b))
    relation([(a, b)], [c])
    check(c == (1, 2, 0, 3), "S4 peripheral cycle")
    check(compose(lift, lift) == cyclic(4, 0), "order two intertwiner")
    for p in (a, b):
        check(compose(lift, p, lift) == inverse(p), "lift implements inversion")
    group = {cyclic(4, 0)}
    while True:
        enlarged = group | {compose(x, y) for x in group for y in (a, b)}
        if enlarged == group:
            break
        group = enlarged
    check(len(group) == 24, "full S4 generated")
    check(rank(subtract(reduced(c), eye(3))) == 2, "exactly one channel")
    v = ((1,), (1,), (1,), (-3,))
    check(mul(permutation_matrix(c), v) == v, "peripheral invariant vector")
    orbit = [sum(mul(permutation_matrix(x), v), ()) for x in group]
    check(rank(orbit) == 3, "peripheral translates span the whole fiber")
    print("PASS  (1,1) irreducible S4 example, one channel and involution lift")


def check_deck(d, p):
    """Check every basis direction of a deck-equivariant sheet operator."""
    deck = permutation_matrix(cyclic(d))
    ident = eye(d)
    powers = [ident]
    for _ in range(1, d):
        powers.append(mul(deck, powers[-1]))
    check(mul(deck, powers[-1]) == ident, "deck period")
    avg = scale(F(1, d), fill(d, d, lambda i, j: sum(x[i][j] for x in powers)))
    hidden = subtract(ident, avg)
    check(mul(avg, avg) == avg == transpose(avg), "orthogonal deck projection")
    check(rank(avg) == 1 and rank(hidden) == d - 1, "channel complement")
    check(mul(deck, avg) == avg, "invariant incoming data")
    comm_rank = operator_rank(d, lambda x: subtract(mul(x, deck), mul(deck, x)))
    check(d * d - comm_rank == d, "dimension of deck commutant")
    check(rank([sum(x, ()) for x in powers]) == d, "independent deck powers")
    means = fill(p, d, lambda i, j: 1)
    blocks = []
    for a in powers:
        check(mul(a, deck) == mul(deck, a), "equivariant power")
        check(rank(mul(avg, a, hidden)) == 0, "zero deck cross block")
        blocks.extend(mul(means, a, hidden))
    check(rank(blocks) == 0, "full Fermi matrix vanishes on every hidden mode")
    check(rank(mul(means, avg)) == 1, "invariant sector remains visible")
    # Independent calculation of the product of all nontrivial twist factors.
    twist_product = det(subtract(eye(d - 1), reduced(cyclic(d))))
    check(twist_product == d, "nontrivial character product at 1")
    return twist_product


# Encode c2 T^2 + (T/pi)(c_log log T + c_lin - log f - j log b_X).
# f is a positive rational, while b_X is left as an unknown formal symbol.
def weyl(chi, r, q, twist, b_scale, j):
    # Integrate the leading identity and digamma densities over [-T,T].
    int_abs = 2 * F(1, 2)
    int_log = (2, -2)  # coefficients of T log T and T
    area_over_pi = 2 * chi
    quad = F(r * area_over_pi, 4) * int_abs
    log_coeff, lin_coeff = (-F(q, 2) * t for t in int_log)
    # The right boundary of log|phi| gives -2 log b times T/(2 pi).
    right_weight = F(-2, 2)
    check(right_weight == -1, "right boundary normalization")
    return (quad, log_coeff, lin_coeff, F(2 ** q) * twist * b_scale, -right_weight * j)


def check_strip_boundary():
    """Count turns over one period for a unitary scalar model of the strip."""
    # w = 2**(1-2s), phi = w**j (w-a)/(1-a*w), 0 < a < 1.
    # On x = Re(s)-1/2 the radius is 2**(-2*x). Traverse a period
    # pi/log 2 starting at half a period, away from the zero.
    # Then w-c crosses the positive real ray at w = +/-radius
    # if w > c. The imaginary velocity there has the sign of -w.
    def turns(radius, c):
        return int(-radius > c) - int(radius > c)

    def winding(radius, j, a):
        return j * turns(radius, 0) + turns(radius, a) - turns(radius, 1 / a)

    left, right = F(1), F(1, 16)  # x = 0, 2
    for j in (1, 2, 3):
        # The leading denominator is b=2**j. In one period T log(2)/pi=1.
        boundary = -weyl(1, 1, 1, 1, 1, j)[4]
        for a in (F(1, 3), F(1, 2), F(3, 4)):
            # Horizontal edges cancel. Only w=a lies in the open annulus.
            check(winding(right, j, a) - winding(left, j, a) == int(right < a < left),
                  "upward right edge minus upward left edge counts the zero")
            check(winding(right, j, a) == boundary,
                  "right boundary contributes -T log(b)/pi per period")
    print("PASS  exact strip boundary signs by winding over one period")


def combine(x, y):
    return (x[0] + y[0], x[1] + y[1], x[2] + y[2], x[3] * y[3], x[4] + y[4])


def check_covers():
    examples = [(1, 2, 2, 2, 1), (1, 3, 3, 4, 3), (0, 5, 5, 6, 6)]
    for g, p, d, genus_up, extra in examples:
        unit = cyclic(d, 0)
        c = cyclic(d)
        relation([(unit, unit)] * g, [c] * p)
        check(len(cycles(c)) == 1, "one lifted cusp for each base cusp")
        chi = 2 * g - 2 + p
        check(2 * genus_up - 2 + p == d * chi, "cover topology")
        twist = check_deck(d, p)
        # Exponents of d in the scalar scattering factor are pairs (1,s).
        incoming_normalization = (0, -1)
        outgoing_scaling = (1, -1)
        c0, c1 = [p * (x + y) for x, y in zip(incoming_normalization,
                                              outgoing_scaling)]
        check(c0 == p and c1 == -2 * p, "determinant width exponents")
        check(c0 * 2 + c1 == 0, "unitarity on real part one half")
        b_scale = d ** ((-c1) // 2)
        base = weyl(chi, 1, p, 1, 1, 1)
        upstairs = weyl(d * chi, 1, p, 1, b_scale, 1)
        hidden = weyl(chi, d - 1, 0, twist ** p, 1, 0)
        check(base == (F(chi, 2), -p, p, 2 ** p, 1), "base coefficients")
        check(hidden == (extra, 0, 0, d ** p, 0), "extra discrete coefficients")
        check(combine(base, hidden) == upstairs, "Weyl additivity and log b sign")
        check(combine(upstairs, upstairs)[0] == d * chi, "two-sided coefficient")
        print(f"PASS  ({g},{p}) degree {d}, hidden Fermi rank 0, "
              f"extra N = {extra} T^2 - {p} log({d}) T/pi to stated order")


def check_scalar_pencil():
    """Two-coordinate boundary model with one cusp vector and one channel."""
    def scalar(a, b=0):
        return complex_block(((a,),), ((b,),))

    def reciprocal(a, b):
        return scalar(F(a, a * a + b * b), F(-b, a * a + b * b))

    # At the real root k the non-kernel block is c+i k, the mean trace
    # is the second coordinate, and h is the off-diagonal form variation.
    for k, c, h in [(2, 3, 5), (3, -2, -4), (1, 0, 2), (4, 7, 0)]:
        ik2 = scalar(0, 2 * k)
        inv = reciprocal(c, k)
        e = mul(ik2, inv)
        s = subtract(e, eye(2))
        du = scale(-h, inv)
        check(mul(s, transpose(s)) == eye(2), "unitary scattering value")
        check(mul(scalar(c, k), e) == ik2, "Eisenstein trace equation")
        check(mul(scalar(c, k), du) == scalar(-h), "differentiated equation")
        check(mul(ik2, du, transpose(s)) == scale(-h, transpose(e)),
              "Fermi pairing including adjoint and sign")
        # Differentiate (k^2-z^2)(k^2+c-z^2+i z)-h^2 t^2 at t=0 twice.
        zpp = scale(F(-h * h, k), inv)
        width = mul(transpose(du), du)
        fermi = scale(F(h * h, 4 * k * k), mul(transpose(e), e))
        check(scalar(zpp[1][0]) == width == fermi, "Fermi width coefficient")
        check((width[0][0] > 0) == (h != 0), "model nondegeneracy")
    print("PASS  exact simple-root Eisenstein and Fermi identities in finite pencils")


def check_clusters():
    """Multiple-state identity, with one observed row and two states."""
    g = complex_block(((2, 0), (0, 3)))
    inv = complex_block(((F(1, 2), 0), (0, F(1, 3))))
    c = complex_block(((1, 2),))
    d = mul(transpose(c), c)
    imag_unit = complex_block(scale(0, eye(2)), eye(2))
    for symmetric, visible in [(((4, 0), (0, 6)), False),
                               (((4, 1), (1, 9)), True)]:
        z = mul(inv, add(complex_block(symmetric), scale(F(1, 2), mul(imag_unit, d))))
        adj = transpose(z)
        h = subtract(mul(g, z, z), mul(imag_unit, d, z))
        check(h == transpose(h), "compressed conservative part is self-adjoint")
        check(operator_rank(4, lambda x: add(mul(x, z), mul(adj, x))) == 16,
              "invertible Sylvester map")
        check(subtract(mul(g, z), mul(adj, g)) == mul(imag_unit, d),
              "cluster dissipation identity")
        # Ordinary trace of a realification is twice the real part.
        im_trace = z[2][0] + z[3][1]
        check(2 * im_trace == trace(mul(inv, d)) / F(2), "total width identity")
        stack = c + mul(c, z)
        check((det(mul(transpose(stack), stack)) > 0) == visible,
              "cluster visibility includes mixed directions")
        # The characteristic resultant is nonzero iff X Z - Z* X has
        # full rank on complex-linear X. Use a real basis of dimension 8.
        basis_images = []
        for i in range(4):
            unit = fill(2, 2, lambda a, b: int(2 * a + b == i))
            for x in (complex_block(unit), complex_block(scale(0, unit), unit)):
                basis_images.append(sum(subtract(mul(x, z), mul(adj, x)), ()))
        check((rank(basis_images) == 8) == visible, "conjugate-root resultant")
    print("PASS  exact cluster trace, Sylvester, rank and resultant tests")


def check_distinct_frequencies():
    """Two nonorthogonal columns of a finite pencil K + iz B*B - z^2 I."""
    half = F(1, 2)
    k = complex_block(((F(5, 4), 1), (1, F(21, 4))), ((0, -half), (half, 0)))
    b = complex_block(((1, 0),), ((0, -1),))
    u = complex_block(((1, 1), (0, 1)))
    z = complex_block(((1, 0), (0, 2)), scale(half, eye(2)))
    imag = complex_block(scale(0, eye(2)), eye(2))
    c = mul(b, u)
    g, d = mul(transpose(u), u), mul(transpose(c), c)
    inv = complex_block(((2, -1), (-1, 1)))
    check(k == transpose(k) and mul(g, inv) == eye(4), "pencil and mass Gram")
    check(add(mul(k, u), mul(imag, transpose(b), c, z)) == mul(u, z, z),
          "invariant pair at frequencies 1 and 2")
    check(g[0][1] != 0 and d[0][1] != 0, "nonzero off-block Gram entries")
    check(subtract(mul(g, z), mul(transpose(z), g)) == mul(imag, d),
          "Sylvester identity across frequency blocks")
    # A realified trace counts each real diagonal entry twice.
    separate = sum(d[i][i] / F(g[i][i]) for i in range(2))
    check(trace(mul(inv, d)) / F(2) == separate == 2 * (z[2][0] + z[3][1]),
          "joint and separate widths agree")
    print("PASS  distinct frequencies with nonzero off-block Gram entries")


def diagonal_witness(dims, r, m):
    """Return a table of rational angles in turns. No roots are rounded."""
    marks = []
    start = 0
    for dim in dims:
        row = {(start + i) % r for i in range(r - dim)}
        marks.append(row)
        start += r - dim
    loads = [sum(i in row for row in marks) for i in range(r)]
    check(max(loads) - min(loads) <= 1, "balanced column loads")
    check(min(loads) >= 2 and max(loads) < len(dims), "column constraints")
    leftover = m - r
    theta = []
    for load in loads:
        inc = min(leftover, load - 2)
        theta.append(F(1 + inc, load))
        leftover -= inc
    check(leftover == 0, "total phase allocation")
    return fill(len(dims), r, lambda j, i: theta[i] if i in marks[j] else F(0))


def check_angles():
    count = 0
    for r in range(2, 6):
        for prefix in product(range(r), repeat=4):
            dims = prefix + (0,)
            total = sum(r - k for k in dims)
            if sum(dims) < r or total < 2 * r:
                continue
            for m in range(r, total - r + 1):
                angles = diagonal_witness(dims, r, m)
                check(tuple(row.count(0) for row in angles) == dims,
                      "exact prescribed peripheral fixed dimensions")
                check(all(0 <= x < 1 for row in angles for x in row), "angle range")
                check(sum(map(sum, angles)) == m, "total phase")
                for col in transpose(angles):
                    check(sum(col).denominator == 1, "diagonal product is identity")
                    check(0 in col, "each character has an ordinary puncture")
                # Last centered row of the SU(r) alcove after central rotation.
                row = sorted(angles[-1])
                a = m % r
                center = [t - sum(row) / r + F(a, r) for t in row]
                cut = r - a
                rotated = [t - 1 for t in center[cut:]] + center[:cut]
                # A repeated phase at the cut becomes opposite endpoints
                # of the closed alcove, with difference exactly one.
                spread = rotated[-1] - rotated[0]
                check(sum(rotated) == 0 and rotated == sorted(rotated)
                        and spread <= 1, "affine alcove rotation")
                check((spread == 1) == (a > 0 and row[cut - 1] == row[cut]),
                      "boundary exactly at a split repeated phase")
                check(sorted(t % 1 for t in rotated) == sorted(t % 1 for t in center),
                      "rotation preserves central translate")
                count += 1
    print(f"PASS  {count} exact five-puncture diagonal witnesses in ranks 2 through 5")


def check_quartic_rank():
    """Check the two-step pencil at k=1 through the fourth power of t."""
    for coupling, expected in [(((1, 1), (0, 1)), 2),
                               (((1, 1), (0, 0)), 1),
                               (((0, 0), (0, 0)), 0)]:
        lmat = complex_block(coupling)
        ident = eye(4)
        zero = scale(0, ident)
        imag = complex_block(scale(0, eye(2)), eye(2))
        outgoing = add(ident, imag)
        reciprocal = scale(F(1, 2), subtract(ident, imag))
        check(mul(outgoing, reciprocal) == ident, "outgoing inverse at 1")
        # U has blocks I, Y, C. The first trace C_1 vanishes, and
        # C_2 = L/(1+i). W = I-Z^2 starts in degree two.
        y1 = scale(-1, ident)
        c1 = zero
        c2 = mul(reciprocal, lmat)
        check(add(ident, y1) == zero == mul(outgoing, c1), "first variation")
        check(add(mul(lmat, y1), mul(outgoing, c2)) == zero, "second trace")
        gram = mul(transpose(c2), c2)
        check(gram == scale(F(1, 2), mul(transpose(lmat), lmat)), "quartic Gram")
        check(rank(c1) == 0 and rank(gram) == 2 * expected, "complex Fermi ranks")
        # The middle block fixes Y_3. The first gives W_4 = -Y_3.
        w2 = scale(-1, y1)
        y3 = subtract(scale(-1, mul(y1, w2)), mul(transpose(lmat), c2))
        z2 = scale(F(-1, 2), w2)
        z4 = scale(F(1, 2), subtract(y3, mul(z2, z2)))
        check(subtract(z4, transpose(z4)) == mul(imag, gram),
              "fourth-order width from the characteristic equation")
    print("PASS  finite pencil with first Fermi rank 0 and quartic ranks 2, 1, 0")


def main():
    derivatives()
    rotation_and_labels()
    ordered_weights()
    repetition_coefficients()
    switches()
    matrix_checks()
    covering_checks()
    plane_checks()
    gamma_diagnostic()
    threshold_diagnostic()
    check_one_cusp()
    check_one_channel()
    check_tower()
    check_strip_boundary()
    check_covers()
    check_scalar_pencil()
    check_clusters()
    check_distinct_frequencies()
    check_angles()
    check_quartic_rank()
    print("PASS  finite checks completed.")
    print("MANUSCRIPT CONCLUSION  Universal Fermi nondegeneracy is false "
          "(cyclic covers, Section 17).")


if __name__ == "__main__":
    main()
