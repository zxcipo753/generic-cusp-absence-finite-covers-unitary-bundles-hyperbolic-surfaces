#!/usr/bin/env python3
"""Finite checks for the paper on cusp forms in finite covers and unitary bundles.

Rational arithmetic and finite fields are used for the exact examples.
The gamma and threshold tests use floating point without interval bounds.
No spectral problem is solved.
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


def eye(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def mul(a, b):
    cols = list(zip(*b))
    check(len(a[0]) == len(b), "matrix shapes")
    return [[sum(u*v for u, v in zip(row, col)) % P for col in cols] for row in a]


def lin(*pairs):
    return [[sum(c*a[i][j] for c, a in pairs) % P
             for j in range(len(pairs[0][1][0]))] for i in range(len(pairs[0][1]))]


def invert_det(a):
    n = len(a)
    rows = [x[:] + y for x, y in zip(a, eye(n))]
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
    cosine = [row + row for row in eye(n)]
    sine = eye(n) + lin((-1, eye(n)))
    lhs = mul(cosine, mul(r, mul(a, mul(r, sine))))
    rhs = lin((1, block(a, 1, 1)), (-1, block(a, 0, 0)),
              (z*z, block(a, 0, 1)), (-inv(z*z), block(a, 1, 0)))
    check(lhs == rhs, ("return identity", n, z))
    return lhs


def matrix_checks():
    # Deliberately allow singular diagonal blocks and multiplicities.
    count = 0
    for n in range(1, 6):
        identity = eye(2*n)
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
                eff = mul(resolvent, a)
                check(lin((1, a), (t, mul(a, eff))) == eff, ("trace resolvent", n, h, t))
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
    center = lin((-1, eye(4)))
    check(mul(i, i) == mul(j, j) == center, "squares of quaternion units")
    comm = mul(mul(i, j), mul(invert_det(i)[0], invert_det(j)[0]))
    check(comm == center and mul(comm, center) == eye(4), "peripheral relation")
    check(invert_det(lin((1, center), (-1, eye(4))))[1], "peripheral fixed vector")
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


if __name__ == "__main__":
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
    print("Finite checks passed. No formal or numerical proof of spectral absence is implied.")

