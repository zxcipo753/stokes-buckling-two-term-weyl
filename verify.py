"""Finite checks for the two surface coefficients. Python 3, standard library.

Complex arithmetic in the reflection and determinant checks uses rational
pairs. Bessel signs and root brackets use integers. The Riesz estimates
are diagnostics, independent of the proof of the asymptotic remainder.
"""
from fractions import Fraction
from itertools import combinations
from math import comb, gamma, isclose, pi, sqrt


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def plus(*terms):
    return tuple(map(sum, zip(*terms)))


def times(left, right):
    a, b = left
    c, d = right
    return a*c - b*d, a*d + b*c


def scale(s, value):
    return s*value[0], s*value[1]


def conjugate(value):
    return value[0], -value[1]


def norm2(value):
    return times(value, conjugate(value))[0]


def divide(left, right):
    return scale(Fraction(1, norm2(right)), times(left, conjugate(right)))


def minus(left, right):
    return plus(left, scale(-1, right))


def determinant(matrix):
    (a, b), (c, d) = matrix
    return minus(times(a, d), times(b, c))


def identity_minus(matrix, radius):
    return [[minus((int(i == j), 0), scale(radius, x))
             for j, x in enumerate(row)] for i, row in enumerate(matrix)]


def check_determinants():
    """J is the first coordinate embedding. Include negative, null and positive endpoints."""
    for a, b, c in [(3, 2, -4), (0, 1, 0), (-2, -5, -3)]:
        shifted = [[(a, 1), (b, 0)], [(b, 0), (c, 1)]]
        adjugate = [[(c, 1), (-b, 0)], [(-b, 0), (a, 1)]]
        correction = [[divide(times((0, 2), x), determinant(shifted))
                       for x in row] for row in adjugate]
        unitary = identity_minus(correction, 1)
        for i, row in enumerate(unitary):
            for j, other in enumerate(unitary):
                gram = plus(*(times(x, conjugate(y)) for x, y in zip(row, other)))
                require(gram == (int(i == j), 0), "unitarity")
        for shift in [-a-1, -a, -a+1]:
            phase = divide((shift, -1), (shift, 1))
            product = [[times(row[0], phase), row[1]] for row in unitary]
            require(product[0][1] != times(phase, unitary[0][1]), "commuting test")
            for r in [0, Fraction(1, 3), Fraction(2, 3), 1]:
                den = identity_minus(unitary, r)
                num = identity_minus(product, r)
                inv00 = divide(den[1][1], determinant(den))
                compressed = plus((shift, -1), times((0, 2), inv00))
                ratio = divide(determinant(num), determinant(den))
                require(compressed == times((shift, 1), ratio), "determinant ratio")
                if r < 1:
                    require(compressed[1] > 0, "upper half-plane")
                else:
                    require(compressed == (a+shift, 0), "endpoint sign")
                    require((determinant(num) == (0, 0)) == (a+shift == 0), "kernel")
    print("Cayley identity and phase signs passed for 36 exact cases.")


def transpose(matrix):
    return list(zip(*matrix))


def product(left, right):
    return [[sum(a*b for a, b in zip(row, col)) for col in transpose(right)]
            for row in left]


def compress(matrix, frame):
    return product(transpose(frame), product(matrix, frame))


def check_congruences():
    """Check the three matrix identities after clearing the square roots."""
    triples = [(15, 8, 17), (7, 24, 25)]
    # b and c are the scalar and full tangential Cayley input matrices.
    # a is the static matrix after congruence by sqrt(s).
    j = [[Fraction(3, 5), 0], [Fraction(4, 5), 0], [0, 1]]
    b = [[2, -5], [-5, 1]]
    c = [[-1, 2, 6], [2, 1, 4], [6, 4, -3]]
    a = [[1, 9], [9, 2]]
    require(product(transpose(j), j) == [[1, 0], [0, 1]], "isometric frame")
    proj = product(j, transpose(j))
    require(product(proj, c) != product(c, proj), "polarization mixing")
    for order in (triples, triples[::-1]):
        t = [Fraction(x, z) for x, y, z in order]
        s = [Fraction(y, z) for x, y, z in order]
        k = [[s[i]*int(i == l) for l in range(2)] for i in range(2)]
        k += [[x*t[l] for l, x in enumerate(row)] for row in j]
        require(product(transpose(k), k) == [[1, 0], [0, 1]], "full isometry")
        g = [row + [0]*3 for row in b] + [[0]*2 + row for row in c]
        full = compress(g, k)
        longitudinal = compress(c, j)
        for i in range(2):
            for l in range(2):
                # Compare entries after multiplication by sqrt(s_i s_l).
                static = a[i][l]
                mb = static + s[i]*b[i][l]*s[l]
                ms = -static + t[i]*longitudinal[i][l]*t[l]
                require(mb+ms == full[i][l], "static cancellation and congruence")
            require(s[i]*(t[i]/s[i]) == t[i], "buckling diagonal")
            require(t[i]**2/s[i]*(-s[i]/t[i]) == -t[i], "Stokes diagonal")
    print("Scalar, tangential and direct-sum congruences passed.")


def check_normal_modes():
    zero = (0, 0)
    for k, s in [(3, 4), (4, 3), (5, 12)]:
        z = k*k + s*s
        incident = (1, 0)
        reflected = divide((s, k), (s, -k))
        harmonic = scale(-1, plus(incident, reflected))
        require(norm2(reflected) == 1, "reflection modulus")
        require(plus(incident, reflected, harmonic) == zero, "value trace")
        derivative = plus((0, -s), times((0, s), reflected))
        require(plus(derivative, scale(-k, harmonic)) == zero, "derivative trace")
        require(plus(derivative, scale(k, harmonic)) != zero, "growing mode")
        traces = []
        for exponent, amplitude in [((0, -s), incident), ((0, s), reflected),
                                    ((-k, 0), harmonic)]:
            gradients = (0, k), exponent
            velocity = times(exponent, amplitude), times((0, -k), amplitude)
            pressure = times((0, z), amplitude) if exponent == (-k, 0) else zero
            divergence = plus(*(times(a, b) for a, b in zip(gradients, velocity)))
            require(divergence == zero, "divergence")
            factor = minus((k*k-z, 0), times(exponent, exponent))
            for a, b in zip(gradients, velocity):
                require(plus(times(factor, b), times(a, pressure)) == zero, "pressure")
            traces.append(velocity)
        require(all(plus(*v) == zero for v in zip(*traces)), "no slip")
        require((-k, Fraction(k*k, s)) == times((0, Fraction(k, s)), (k, s)),
                "relative phase")
    for k, root in [(5, 3), (13, 5), (17, 15), (10001, 9999)]:
        buck = Fraction(k-root, k*k-root*root)
        stokes = Fraction(1, root) - buck
        require(buck == Fraction(1, k+root) > 0, "scalar elliptic sign")
        require(stokes == Fraction(k, root)*buck > 0, "vector elliptic sign")
    print("Reflection, pressure, velocity traces and evanescent signs passed.")


def constants(d):
    omega = pi**(d/2)/gamma(1+d/2)
    loss = gamma(d/2)/(2*sqrt(pi)*gamma((d+1)/2))
    return omega/(2*pi)**d, loss


def check_gamma():
    # The odd entries give Gamma(j/2)/sqrt(pi), the even ones Gamma(j/2).
    g = {1: Fraction(1), 2: Fraction(1)}
    for j in range(1, 35):
        g[j+2] = g[j]*Fraction(j, 2)
    b = {d: g[d]/(2*g[d+1]) for d in range(2, 36)}
    require(b[2] == 1 and b[3] == Fraction(1, 4), "base coefficients")
    for d in range(2, 34):
        require(b[d+2] == Fraction(d, d+1)*b[d], "gamma recurrence")
        require(isclose(float(b[d])/(pi if d % 2 == 0 else 1), constants(d)[1]),
                "gamma normalization")
    print("Gamma factors passed, including b_2 = 1/pi and b_3 = 1/4.")


def bessel_sign(order2, p, q=1):
    """Certify the sign of J_(order2/2)(p/q), removing the positive prefactor.

    The ratio of successive power-series terms at step j is
    -p^2 / (2 q^2 j (order2+2j)). Evaluate two consecutive truncations
    over the same positive denominator. The tail alternates with
    decreasing size beyond the truncation. Fail if the signs disagree.
    """
    require(p > 0 and q > 0 and order2 >= -1, "Bessel arguments")
    length = 2*((p+q-1)//q) + 20
    den = num = 1
    a, b = -p*p, 2*q*q
    for j in range(length, 0, -1):
        den *= b*j*(order2+2*j)
        num = den + a*num
    other = num - a**length
    require((num > 0 and other > 0) or (num < 0 and other < 0), "unresolved sign")
    return 1 if num > 0 else -1


def radial_counts(d, r):
    """Use interlacing j_(nu,k) < j_(nu+1,k) < j_(nu,k+1).

    The count at the next lower order increases by zero or one.
    All positive zeros are simple, so the sign determines the parity.
    In dimensions >= 2 the order at r is at least r. In dimension 1
    start one step higher to ensure that the first positive zero
    of the starting order exceeds r.
    """
    start = r + int(d == 1)
    counts = [0]*(start+1)
    for n in range(start-1, -1, -1):
        sign = bessel_sign(2*n+d-2, r)
        counts[n] = counts[n+1] + int(sign != (-1)**counts[n+1])
    return counts


def multiplicities(d, n):
    if d == 2:
        return (1, 1) if n == 1 else (2, 2)
    return 2*n-1, 2*n+1 + (2*n-1 if n >= 2 else 0)


def spectra(d, r):
    counts = radial_counts(d, r)
    base = sum((2*n+1 if d == 3 else 1 if n == 0 else 2)*count
               for n, count in enumerate(counts))
    physical = tuple(sum(multiplicities(d, n)[j]*counts[n] for n in range(1, r))
                     for j in range(2))
    if d == 2:
        require(physical == (base-counts[0]-counts[1],)*2, "disk shift")
    else:
        require(base-physical[0] == 2*sum(counts)-counts[0], "ball buckling shift")
        require(2*base-physical[1] == 2*sum(counts)+counts[1], "ball Stokes shift")
    print(f"d={d}, R={r:3d}   Dirichlet {base:9d}   buckling {physical[0]:9d}"
          f"   Stokes {physical[1]:9d}")
    return counts, physical


def brackets(order2, r, bits):
    """Enclose every positive zero below r in a dyadic interval.

    For nu >= 1 the first zero exceeds nu. By Sturm comparison for
    sqrt(x) J_nu(x), consecutive positive roots are more than pi apart.
    Thus each sign change on the mesh of width at most three is unique.
    """
    left, s = order2//2, 1
    while left < r:
        right = min(left+3, r)
        t = bessel_sign(order2, right)
        if s != t:
            lo, hi = left, right
            for j in range(1, bits+1):
                mid = lo+hi
                if bessel_sign(order2, mid, 1 << j) == s:
                    lo, hi = mid, 2*hi
                else:
                    lo, hi = 2*lo, mid
            yield lo, hi
        left, s = right, t


def moment(power):
    return 8.0/((power+2)*(power+4))


def riesz_test(d, counts):
    """Bracket sum (1-k^2/R^2)^2 over all frequencies k<R, then normalize."""
    r, bits = len(counts)-1, 25
    q = 1 << bits
    norm = (r*q)**2
    sums = [[0, 0], [0, 0]]
    nroots = 0
    for n in range(1, r):
        pairs = list(brackets(2*n+d-2, r, bits))
        require(len(pairs) == counts[n], "mesh and interlacing counts differ")
        nroots += len(pairs)
        for lo, hi in pairs:
            require(0 < hi-lo <= 3 and hi <= r*q, "root enclosure")
            for i, mult in enumerate(multiplicities(d, n)):
                sums[i][0] += mult*(norm-hi*hi)**2
                sums[i][1] += mult*(norm-lo*lo)**2
    volume = pi**(d/2)/gamma(1+d/2)
    surface = d*volume
    print(f"  Enclosed {nroots} zeros by order, width at most {3/q:.2g}.")
    for i, name in enumerate(("buckling", "Stokes")):
        rank = 1 if i == 0 else d-1
        leading = rank*constants(d)[0]*volume
        target = -constants(d-1)[0]*surface*(rank/4+constants(d)[1])
        expected = -0.5-2/pi if d == 2 else -(2+i)/4
        require(isclose(target, expected), "coefficient on the unit ball")
        low, high = [Fraction(z, norm**2) for z in sums[i]]
        require(0 <= high-low < Fraction(1, 1000), "Riesz enclosure width")
        estimates = [(float(x)-leading*moment(d)*r**d)/(moment(d-1)*r**(d-1))
                     for x in (low, high)]
        require(max(abs(x-target) for x in estimates) < 2.5/r, "finite Riesz test")
        print(f"  {name:8s}  estimated B {sum(estimates)/2: .8f}   limit {target: .8f}")


def harmonic_dim(d, j):
    """Dimension by homogeneous polynomials minus their Laplacians."""
    if j < 0:
        return 0
    return comb(d+j-1, j) - (comb(d+j-3, j-2) if j >= 2 else 0)


def check_dimension_drop():
    """Assemble the Stokes channels before subtraction, including the missing monopole."""
    cases, values = 0, set()
    for d in range(3, 11):
        for r in (1, 2, 3, 4, 5, 8, 12, 19, 32, 63, 96):
            counts = radial_counts(d, r)
            lower = radial_counts(d-2, r)
            a = [harmonic_dim(d, j) for j in range(r+2)]
            scalar = sum(a[j]*counts[j] for j in range(r))
            buck = sum(a[j]*counts[j+1] for j in range(r))
            stokes = 0
            for j in range(r):
                tangent = d*a[j]-a[j+1]-harmonic_dim(d, j-1)
                require(tangent >= 0, "negative tangential rank")
                stokes += tangent*counts[j]
                if j > 0:
                    stokes += a[j]*counts[j+1]
            low_dir = sum(harmonic_dim(d-2, j)*lower[j] for j in range(r))
            if d == 3:
                # The unit interval has eigenfrequencies n*pi/2.
                require(low_dir == 2*r*1000000//3141593 == 2*r*1000000//3141592,
                        "cosine and sine modes on the interval")
            err = low_dir - ((d-2)*scalar + buck - stokes)
            require(err == lower[0]-counts[1] and err in (0, 1), "dimension drop")
            require(scalar-buck == sum(harmonic_dim(d-1,j)*counts[j] for j in range(r)),
                    "first angular difference")
            values.add(err)
            cases += 1
    require(values == {0, 1}, "both endpoints of the bound")
    print(f"Dimension drop and angular ranks passed for {cases} strict counts in d=3,...,10.")


def add_forms(*terms):
    result = {}
    for form in terms:
        for a, c in form.items():
            result[a] = result.get(a, 0) + c
    return {a:c for a,c in result.items() if c}


def multiple(c, form):
    return {a:c*x for a,x in form.items() if c*x}


def exterior(v, form, contract=False):
    """Exterior multiplication or interior product in an orthonormal basis."""
    result = {}
    for a, x in form.items():
        for i, y in enumerate(v):
            if not y or ((i in a) != contract):
                continue
            r = sum(j < i for j in a)
            b = a[:r] + (a[r+1:] if contract else (i,)+a[r:])
            result[b] = result.get(b, 0) + (-1)**r*x*y
    return {a:c for a,c in result.items() if c}


def check_exterior():
    cases = 0
    for m in range(1, 7):
        nu = [0]*m+[1]
        eta, s = (([Fraction(3,5)], Fraction(4,5)) if m == 1 else
                  ([Fraction(9,17), Fraction(12,17)]+[0]*(m-2), Fraction(8,17)))
        eta.append(0)
        t2 = sum(x*x for x in eta)
        require(t2+s*s == 1, "unit direction")
        for j in range(m+1):
            rank = 0
            for a in combinations(range(m), j):
                f = {a:Fraction(1)}
                g = exterior(eta, f, True)
                long = multiple(1/t2, exterior(eta, g))
                trans = add_forms(f, multiple(-1, long))
                require(not exterior(eta, trans, True) and not exterior(eta, long),
                        "complementary polarizations")
                rank += trans.get(a, 0)
                bf = exterior(eta, f)
                kstar_k = add_forms(multiple(s*s, trans), long, exterior(eta, bf, True))
                require(kstar_k == f, "full compression isometry")
                weight = add_forms(multiple(s, trans), multiple(1/s, long))
                for sign in (-1, 1):
                    c = sign*s
                    v = eta[:-1]+[c]
                    amplitude = add_forms(f, multiple(-1/c, exterior(nu, g)))
                    require(not exterior(v, amplitude, True), "transverse lift")
                    row = exterior(nu, exterior(v, amplitude), True)
                    require(row == multiple(sign, weight), "endpoint weight")
                    cases += 1
            require(rank == comb(m-1,j), "co-closed symbol rank")
            if j:
                require(comb(m-1,j-1)+comb(m-1,j) == comb(m,j), "rank recurrence")
    print(f"Exterior-algebra checks passed for {cases} signed endpoint amplitudes.")


def main():
    check_normal_modes()
    check_determinants()
    check_congruences()
    check_gamma()
    check_exterior()
    check_dimension_drop()
    for d, benchmark, expected in [(2, 500, (61940, 61940)),
                                   (3, 300, (1864505, 3751074))]:
        for r in (32, 64, 128):
            counts, _ = spectra(d, r)
            riesz_test(d, counts)
        _, results = spectra(d, benchmark)
        require(results == expected, "benchmark count")
    print("All finite checks passed.")


if __name__ == "__main__":
    main()
