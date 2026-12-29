"""Finite controls for measured reflection words, formal paths and Weyl counts.

Run with OMP_NUM_THREADS=1 python3 -B verify.py. Only the standard library is
needed. The cube counts are exact and their normalized comparison is numerical.
"""

from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import gcd, isqrt, pi
from random import Random

rng = Random(733119)


def check(test, message):
    if not test:
        raise ArithmeticError(message)


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def add(x, y):
    return tuple(a + b for a, b in zip(x, y))


def scale(c, x):
    return tuple(c * a for a in x)


def omega(x, y):
    n = len(x) // 2
    return dot(x[:n], y[n:]) - dot(y[:n], x[n:])


def basis(m, i):
    return tuple(int(j == i) for j in range(m))


def linear(cols, v):
    return tuple(dot(row, v) for row in zip(*cols))


def random_vec(n):
    return tuple(rng.randrange(-5, 6) for _ in range(n))


def random_matrix(n):
    return tuple(random_vec(n) for _ in range(n))


def sym(n):
    a = random_matrix(n)
    return tuple(add(x, y) for x, y in zip(a, zip(*a)))


def mat(a, v):
    return tuple(dot(row, v) for row in a)


def transpose(a):
    return tuple(zip(*a))


def compose(a, b):
    return tuple(tuple(dot(row, col) for col in zip(*b)) for row in a)


def madd(a, b):
    return tuple(add(row, col) for row, col in zip(a, b))


def flights_and_pencils():
    # F(-b) diag(I,I) K(M) F(a), in feet independent of the marks.
    # An extra infinitesimal free shear R is inserted *after* K.
    # The image of u(t) remains a pencil for scalar R, with b(t)
    # determined from the input rate minus the extra shear.
    runs = 0
    for m in range(2, 9):
        for _ in range(30):
            a, b, da, r = random_vec(4)
            if r == 0:
                r = 3
            k = sym(m)
            h = add(scale(10, basis(m, 0)), random_vec(m))
            dh = random_vec(m)

            def flight(z, d):
                return add(z[:m], scale(d, z[m:])) + z[m:]

            def kick(z):
                return z[:m] + add(z[m:], mat(k, z[:m]))

            def J(z):
                return flight(kick(flight(z, a)), -b)

            def dJ(z):
                y = kick(flight(z, a))
                return scale(r, y[m:]) + (0,) * m

            x, y = random_vec(2 * m), random_vec(2 * m)
            check(omega(J(x), J(y)) == omega(x, y), "symplectic")
            check(omega(dJ(x), J(y)) + omega(J(x), dJ(y)) == 0, "linearized")
            u = scale(-a, h) + h
            out = J(u)
            check(out == scale(-b, h) + h, "pencil")
            du = add(scale(-da, h), scale(-a, dh)) + dh
            dout = add(J(du), dJ(u))
            hp = out[m:]
            dhp = dout[m:]
            db = da - r
            check(dout[:m] == add(scale(-db, hp), scale(-b, dhp)), "moving endpoint")
            defect = omega(dJ(u), out)
            check(
                defect != 0 and -db * dot(hp, hp) == defect - da * dot(h, h), "WJ sign"
            )
            runs += 1
    return runs


def rank_patterns():
    runs = 0
    totals = []
    expected = {6: (1, 33, 239, 231), 7: (1, 14, 56, 56, 1)}
    for q in (6, 7):
        histogram = [0] * q
        pairs = [p for p in combinations(range(q), 2) if p[1] - p[0] not in (1, q - 1)]

        def pair(a, b):
            return tuple(sorted((a % q, b % q)))

        twos = {pair(a, a + 2) for a in range(q)}
        threes = {pair(a, a + 3) for a in range(q)}

        def greedy(bad, cut):
            kept, skip = [], {}
            for t in range(q):
                b = (t + cut) % q
                hits = tuple(i for i in kept if pair(i, b) in bad)
                if hits:
                    skip[b] = hits
                else:
                    kept.append(b)
            return kept, skip

        escape = 0
        for vals in product((0, 1), repeat=len(pairs)):
            bad = {p for p, v in zip(pairs, vals) if v}
            omit = min(len(greedy(bad, c)[1]) for c in range(q))
            if q == 6 and not twos.issubset(bad):
                histogram[omit] += 1
                check(omit <= 3, "period six cut")
            if q == 7 and not (twos & bad):
                histogram[omit] += 1
                check((omit > 3) == (bad == threes), "seven exceptional pattern")
                if omit > 3:
                    check(
                        greedy(bad, 0)
                        == ([0, 1, 2], {3: (0,), 4: (0, 1), 5: (1, 2), 6: (2,)}),
                        "partners",
                    )
                    escape += 1
            runs += 1
        bins = expected[q]
        check(
            tuple(histogram) == bins + (0,) * (q - len(bins)),
            "minimum omissions over all cuts, period %d" % q,
        )
        totals.append(escape)
    check(totals == [0, 1], "unique exceptional case with full two-flight pairs")
    check(runs == 16896, "total masks enumerated")
    return runs


def order_checks():
    # e[r] is the bit immediately before B. Older bit values at
    # later retained positions are arbitrary, testing a superset.
    for a, b, rp, rr in product((-1, 0, 1), repeat=4):
        if a * rp == b * rr:
            check(-a * b * rp == -b * b * rr, "projection weight")
            if a == 0 and b != 0:
                check(rr == 0, "one-sided orthogonality")
    count = 0
    for n in range(2, 6):
        ps = list(combinations(range(n), 2))
        for t in product((0, 1), repeat=n + len(ps)):
            e = t[:n]
            old = dict(zip(ps, t[n:]))

            def chi(i, a):
                return e[a] - (old[a, i] if a < i else 0) if a != i else 0

            for i in range(n):
                for r in range(i):
                    if chi(i, r) * chi(r, i):
                        check(
                            e[i] == 1 and all(chi(a, i) == 1 for a in range(i)),
                            "last crossing",
                        )
                        count += 1
    check(count == 83506, "crossing incidences")
    return count


def tensor_models():
    # Abstract reciprocal commutator tensors on a symplectic vector
    # space. These test the identities locally, not their realization
    # as billiard orbits. Independent blocks give arbitrary multiplicity.
    runs = 0
    for rank in (1, 2, 3, 4):
        m = 6 * rank

        def q(r, a):
            return basis(2 * m, 6 * r + a)

        def k(r, a):
            return basis(2 * m, m + 6 * r + a)

        for _ in range(12):
            weights = [rng.randrange(1, 5) for _ in range(rank)]
            p = linear([k(r, 1) for r in range(rank)], weights)
            v = linear([q(r, 0) for r in range(rank)], weights)
            Y = random_vec(2 * m)
            Y = add(Y, scale(10, q(0, 2)))
            projection = 0
            outside = 0
            term_values = []
            for j, h in enumerate((1, -2, 1)):
                # chi(i,j) can have either sign. chi(j,i)=1.
                sig = rng.choice((-1, 1))
                tv = (0,) * (2 * m)
                kv = (0,) * (2 * m)
                for r in range(rank):
                    w = add(q(r, 1), q(r, j + 3))
                    l = scale(sig, add(k(r, 0), scale(j - 1, k(r, 2))))
                    check(sig * omega(p, w) == omega(l, v), "reciprocity")
                    check(omega(l, w) == 0 and omega(l, p) == 0, "pencil annihilator")

                    def alt(x, y):
                        return h * (
                            omega(w, x) * omega(l, y) - omega(w, y) * omega(l, x)
                        )

                    x, y, z = [random_vec(2 * m) for _ in range(3)]
                    for u in (w, l):
                        cyclic = sum(
                            alt(a, b) * omega(u, c)
                            for a, b, c in ((x, y, z), (y, z, x), (z, x, y))
                        )
                        check(cyclic == 0, "cyclic tensor")
                    tv = add(tv, scale(alt(Y, p), w))
                    kv = add(kv, scale(alt(p, v), l))
                term = sig * omega(tv, p)
                check(term == omega(kv, Y), "transported contraction")
                term_values.append(term)
                projection += term
                outside += omega(kv, Y)
            check(projection == outside == 0, "projected shape cancellation")
            if any(term_values):
                runs += 1
    check(runs >= 40, "nonzero individual summands must occur")
    return runs


def shape_checks():
    # At a fixed base fiber the actual shape S is fixed. Its field
    # representative S0 + h S1 need not have zero extended derivative.
    # Test a vector in the kernel of the varying part.
    runs = 0
    for m in range(4, 9):
        for _ in range(28):
            S0 = sym(m)
            U = random_vec(2)
            U = (U[0] + 6, U[1]) + (0,) * (m - 2)
            S1 = tuple(scale(u, U) for u in U)
            dx = Q(rng.randrange(1, 10), rng.randrange(1, 10))
            deriv = tuple(scale(dx, row) for row in S1)
            c = random_vec(m - 2)
            y = (0, 0) + c
            check(any(any(row) for row in deriv), "nonzero ambient shape error")
            check(not any(mat(deriv, y)), "zero projected derivative")
            # Skew coefficients in the projected shape calculation.
            P0 = random_matrix(m)
            Ms = [random_matrix(m) for _ in range(3)]
            Ns = [compose(S0, M) for M in Ms]
            for r, t in combinations(range(len(Ms)), 2):
                A = madd(
                    compose(transpose(Ms[r]), Ns[t]), compose(transpose(Ms[t]), Ns[r])
                )
                check(A == transpose(A), "quadratic skew cancellation")
            # Rank-one nonzero column in K, row in U with K intersect U=0.
            # This would violate the remaining symmetry.
            k, v = basis(m, 0), basis(m, 1)
            A = tuple(scale(x, v) for x in k)
            check(A != transpose(A), "disjoint row and column")
            runs += 1
    return runs


def switch_check():
    def check_multiplier(h, hp, t):
        check(h > 0 and hp == t**4 * h, "cosine scaling")
        for e in (0, 1):
            z = (1 - 2 * e) * t**3 * h / hp
            check(e + t * z == 1 - e, "bit flip")
        return 2

    runs = 0
    for m in (2, 3, 5, 7):
        for _ in range(64):
            a = random_vec(m)
            a = add(a, scale(6, basis(m, 0)))
            x = scale(Q(1, 20), random_vec(m))
            c2 = 1 - dot(x, x)
            t = Q(rng.randrange(1, 9), rng.randrange(1, 10))
            b = scale(t, a)
            xb = t * t * dot(a, x)
            h = dot(a, a) * c2 + dot(a, x) ** 2
            hp = dot(b, b) * t * t * c2 + xb**2
            check(c2 > 0, "positive initial cosine square")
            runs += check_multiplier(h, hp, t)

    # Nonparallel a and b_0 with both tangential components specified.
    # Compute the terminal cosine and scalar product directly from y.
    t = Q(3, 5)
    a, b0 = (1, 0), (0, t)
    x, y = (Q(3, 5), 0), (Q(4, 5), Q(9, 25))
    ci2, cb2 = 1 - dot(x, x), 1 - dot(y, y)
    check(a[0] * b0[1] != a[1] * b0[0], "nonparallel switch")
    check(cb2 == t * t * ci2 > 0, "terminal cosine square")
    check(
        dot(b0, y) == t * t * dot(a, x) and dot(b0, b0) == t * t * dot(a, a),
        "switch scalar identities",
    )
    h = ci2 * dot(a, a) + dot(a, x) ** 2
    hp = cb2 * dot(b0, b0) + dot(b0, y) ** 2
    runs += check_multiplier(h, hp, t)
    return runs


def two_det(u, v):
    return u[0] * v[1] - u[1] * v[0]


def prod(items):
    ans = 1
    for item in items:
        ans *= item
    return ans


def odd_twist():
    # All rows have one common omitted factor sqrt(L) per channel.
    # Products of two rows and scalar recurrence coefficients are rational.
    runs = 0
    for n in range(5, 32, 2):
        s = n // 2
        edges = {k * s % n: k % 2 if k < n - 1 else 2 for k in range(n)}
        for m in (3, 4, 6, 8):
            rows = []
            for j in range(m):
                sign = -1 if j == 0 else 1
                x = list(range(n))
                for i, color in edges.items():
                    if j == color:
                        x[(i + s) % n] = i
                d = [x[(i + 1) % n] - x[i] for i in range(n)]
                if n == 7 and j < 3:
                    check(prod(d) == (720, 6, 6)[j], "displayed seven labels")
                if prod(d) * sign < 0:
                    d = [-t for t in d]
                    x = [-t for t in x]
                L = abs(Q(prod(d[1::2]), prod(d[::2])))
                c = [Q(1)]
                for a in d:
                    c.append(1 / (L * c[-1] * a))
                check(c[n] == sign, "twisted scale")
                y = [(a, a * t) for a, t in zip(c, x)]

                def row(i):
                    return scale(sign ** ((i // n) % 2), y[i % n])

                identity = ((1, 0), (0, 1))
                advance = identity
                for i in range(1, n + 1):
                    a, b, f = row(i - 1), row(i), row(i + 1)
                    check(L * two_det(a, b) == L * two_det(b, f) == 1, "oriented area")
                    mu = (a[0] + f[0]) / b[0]
                    check(add(a, f) == scale(mu, b), "Jacobi recurrence")
                    advance = compose(((0, 1), (-1, mu)), advance)
                check(
                    advance == ((sign, 0), (0, sign)),
                    "monodromy before frame correction",
                )
                rows.append(y)
            for a, b in combinations(range(n), 2):
                loss = sum(two_det(y[a], y[b]) == 0 for y in rows)
                check(loss == int(b - a in (s, s + 1)), "pair loss")
            runs += 1
    return runs


def determinant_signs():
    runs = 0
    # Independence under arbitrary basis orientations and repeated diagonal
    # factors of the triangular pairing in Appendix B.
    for n in range(5, 20, 2):
        s = n // 2
        for _ in range(45):
            choices = [rng.choice((-1, 1)) for _ in range(n)]
            change = [rng.choice((-1, 1)) for _ in range(n)]
            dual = prod(
                change[i] * choices[i] * choices[i - s] * change[(i + 1) % n]
                for i in range(n)
            )
            optical = prod(
                change[i] * change[(i + 1) % n] * (-1 if i == n - 1 else 1)
                for i in range(n)
            )
            check(dual == 1 and optical == -1, "determinant obstruction")
            check(
                all((i - s) % n == (i + 1 + s) % n for i in range(n)),
                "common Lagrangian",
            )
            runs += 1
    return runs


def isotropic_series():
    # A finite analogue of the lifting in Appendix C, not a genericity
    # argument. Work mod 101 and t^6 with 10^2 = -1. Intersect
    # (s,(10+t)s,z0) with the graph z=x^2+y.
    mod, deg = 101, 6

    def const(c):
        return (c % mod,) + (0,) * (deg - 1)

    def plus(*arr):
        return tuple(sum(row) % mod for row in zip(*arr))

    def times(a, b):
        return tuple(
            sum(a[k] * b[j - k] for k in range(j + 1)) % mod for j in range(deg)
        )

    def mul(c, a):
        return tuple((c * x) % mod for x in a)

    def inv(a):
        x = [pow(a[0], -1, mod)]
        for j in range(1, deg):
            x.append((-x[0] * sum(a[k] * x[j - k] for k in range(1, j + 1))) % mod)
        check(times(a, x) == const(1), "unit inverse")
        return tuple(x)

    def scalar(a, b):
        return plus(*(times(u, v) for u, v in zip(a, b)))

    t = (0, 1, 0, 0, 0, 0)
    speed = plus(const(10), t)
    vel = (const(1), speed, const(0))
    T = scalar(vel, vel)
    check(
        T == plus(mul(20, t), times(t, t)),
        "odd valuation of sphere leading coefficient",
    )
    runs = 0
    for root in range(mod):
        second = (-10 - root) % mod
        if root >= second or any((4 * r * r + 2) % mod == 0 for r in (root, second)):
            continue
        z0 = root * root + 10 * root
        for r in (root, second):
            x = const(r)
            for j in range(1, deg):
                residual = plus(times(x, x), times(speed, x), const(-z0))
                coef = -residual[j] * pow((2 * r + 10) % mod, -1, mod)
                x = plus(x, tuple(coef if l == j else 0 for l in range(deg)))
            check(
                plus(times(x, x), times(speed, x), const(-z0)) == const(0),
                "intersection lift",
            )
            N = (mul(-2, x), const(-1), const(1))
            check(scalar(N, vel)[0] != 0, "transverse hit")
            rate = mul(-2, times(scalar(N, vel), inv(scalar(N, N))))
            reflected = tuple(plus(u, times(rate, n)) for u, n in zip(vel, N))
            check(scalar(reflected, reflected) == T, "reflection preserves square")
            runs += 1
    check(runs >= 90, "both residue branches")
    return runs


def symp(x, y):
    q, p = x
    r, s = y
    return dot(q, s) - dot(p, r)


def shear(x, t):
    q, p = x
    return (add(q, scale(t, p)), p)


def dilation(x, d):
    q, p = x
    return (scale(d, q), scale(1 / d, p))


def pencil_test():
    # J = dilation(d) shear(t). The paired error is essential.
    p = Q(3, 7), Q(5, 3), Q(-2)
    dp = Q(-1, 3), Q(7), Q(5)
    a, da, t, dt, d, dd = map(Q, [2, 5, -3, 7, 4, 2])
    x = scale(-a, p), p
    y = dp, add(dp, p)
    J = lambda z: dilation(shear(z, t), d)
    check(symp(J(x), J(y)) == symp(x, y), "symplectic transport")
    b = d**2 * (a - t)
    db = 2 * d * dd * (a - t) + d**2 * (da - dt)
    pp = scale(1 / d, p)
    check(J(x) == (scale(-b, pp), pp), "pencil equation")
    dJx = add(scale(dd, shear(x, t)[0]), scale(d * dt, p)), scale(-dd / d**2, p)
    error = symp(dJx, J(x))
    check(da * dot(p, p) - db * dot(pp, pp) == error != 0, "signed paired error")
    check(symp(((Q(1),), (Q(0),)), ((Q(0),), (Q(1),))) == 1, "shear sign")
    print("Pencil equation and nonzero paired error verified over the rationals.")


def interval_test():
    # Four unit flights with symmetric matrix kicks in a 2D screen.
    # Every proper subinterval is nonfocal. This is a model of the
    # projected variation test, without a measured-return hypothesis.
    kicks = [(1, 1, -1), (0, 1, 2), (Q(7, 4), 1, -1)]

    def apply(S, x):
        a, b, c = S
        return a * x[0] + b * x[1], b * x[0] + c * x[1]

    def run(q, p, S):
        p = add(p, scale(-1, apply(S, q)))
        return add(q, p), p

    determinants = {
        (0, 0): 2,
        (0, 1): -5,
        (0, 2): 0,
        (1, 1): -1,
        (1, 2): Q(-5, 4),
        (2, 2): Q(-1, 4),
    }
    for i in range(3):
        x = u = (1, 0)
        y = v = (0, 1)
        for j in range(i, 3):
            x, u = run(x, u, kicks[j])
            y, v = run(y, v, kicks[j])
            det = x[0] * y[1] - x[1] * y[0]
            check(det == determinants[i, j], "angular block determinant")
            check((det == 0) == ((i, j) == (0, 2)), "shortest deficient interval")
    for coefficients in ((1, 2, -3), (1, 2, -2)):
        q = p = (1, 2)
        dq = dp = (0, 0)
        pairings = []
        for j, (S, e) in enumerate(zip(kicks, coefficients)):
            check(q != (0, 0), "injective Jacobi projection")
            E = (e, 0, 0) if j < 2 else (0, 0, e)
            force = apply(E, q)
            pairings.append(dot(q, force))
            dq, dp = run(dq, add(dp, scale(-1, force)), S)
            q, p = run(q, p, S)
        check((q, p) == ((0, 0), (8, 1)), "endpoint fixing")
        check(pairings == list(coefficients), "nonzero individual kick pairings")
        check(symp((dq, dp), (q, p)) == sum(pairings), "projected variation formula")
        check((dq, dp) != ((0, 0), (0, 0)), "differential varies even at zero pairing")
    print(
        "Shortest deficient interval verified with both zero and nonzero total pairing."
    )


def greedy(rows, start=0):
    n = len(rows)
    used = 0
    sel, omit = [], []
    for k in range(start, n + start):
        i = k % n
        if rows[i] & used:
            omit.append(i)
        else:
            used |= 1 << i
            sel.append(i)
    return sel, omit


def first_risk(rows, start=0):
    """Overestimate risks using only adjacency, contact and star exclusion.

    Earlier flips of a candidate active site may occur at ANY earlier
    deficient omissions. Test the graph containing all individually
    possible crossing edges. A nonstar connected component must
    contain a triangle or a simple three-edge path as a subgraph.
    """
    sel, omit = greedy(rows, start)
    n = len(rows)
    if len(omit) < 4 or len(sel) < 3:
        return None
    order = lambda x: (x - start) % n
    for h in range(1, len(omit) - 2):
        b = omit[h]
        later = sum(1 << x for x in omit[h + 1 : -1])
        active = [
            i
            for i in sel
            if order(i) < order(b) and rows[b] >> i & 1 and rows[i] & later
        ]
        if len(active) < 3:
            continue
        edges = set()
        for i, j in combinations(active, 2):
            if any(order(a) > order(j) and (rows[i] >> a & 1) for a in omit[:h]):
                edges.add((i, j))
                edges.add((j, i))
        for i, j, k in combinations(active, 3):
            if {(i, j), (i, k), (j, k)} <= edges:
                # j must be off at k, then back on by B to cross i.
                if any(
                    order(j) < order(a) < order(k) and (rows[j] >> a & 1)
                    for a in omit[:h]
                ):
                    return sel, omit, b
        if len(active) >= 4 and any(
            (i, j) in edges and (j, k) in edges and (k, l) in edges
            for i, j, k, l in permutations(active, 4)
        ):
            return sel, omit, b
    return None


def all_graphs(n):
    # One toggle per graph, using the binary reflected Gray code.
    free = [(i, j) for i, j in combinations(range(n), 2) if 1 < j - i < n - 1]
    rows = [0] * n
    yield rows
    for code in range(1, 1 << len(free)):
        i, j = free[(code & -code).bit_length() - 1]
        rows[i] ^= 1 << j
        rows[j] ^= 1 << i
        yield rows


def rank_tests():
    for n in range(3, 9):
        count = risks = 0
        for rows in all_graphs(n):
            count += 1
            risk = first_risk(rows)
            if risk is None:
                continue
            risks += 1
            sel, omit, b = risk
            check(
                n == 8
                and b == 5
                and sel == list(range(4))
                and omit == list(range(4, 8)),
                ("unexpected first risk", rows, risk),
            )
            check(first_risk(rows, b) is None, ("risk on recut", rows))
        check(count == 1 << (n * (n - 3) // 2), "rank graph count")
        check(risks == (168 if n == 8 else 0), "initial graph risks")
        print(
            f"q={n}  binary rank graphs={count}  initial risks={risks}  risks after recut=0"
        )
    heptagon = [(1 << ((i + 3) % 7)) | (1 << ((i + 4) % 7)) for i in range(7)]
    sel, omit = greedy(heptagon)
    check((sel, omit) == ([0, 1, 2], [3, 4, 5, 6]), "heptagon cut")
    check([heptagon[i] & 7 for i in omit] == [1, 3, 6, 4], "heptagon partners")


def terminal_test():
    # Ring map Z[cuberoot(2)] --> F_101. A nonzero residue rules out zero.
    p, t = 101, 26
    check(t**3 % p == 2, "cube root")
    I = range(4)
    basis = lambda i: tuple(int(i == j) for j in range(6))
    nil = basis(-1)
    M = [[0 if i == j else -t if i + j == 3 else 1 for j in I] for i in I]
    v = [(basis(i), nil) for i in I]
    k = [(nil, tuple(-x for x in M[i]) + (-i, 1)) for i in I]
    z = [((1, 1, 1, 1, 0, 0), basis(i)) for i in I]

    def wedge(j, x, y):
        return symp(v[j], x) * symp(k[j], y) - symp(v[j], y) * symp(k[j], x)

    def terminal(j, x, y):
        return scale(wedge(j, x, y), k[j][0]), scale(wedge(j, x, y), k[j][1])

    def initial(j, x, y):
        return scale(wedge(j, x, y), v[j][0]), scale(wedge(j, x, y), v[j][1])

    for i in I:
        for j in I:
            check(symp(k[i], v[j]) == M[i][j] == M[j][i], "reciprocity")
        check(sorted(M[i]) == [-t, 0, 1, 1], "formal cubic sum 2-t^3")
        check(sum(a**3 for a in M[i]) % p == 0, "old diagonal identity")
        for x in v + z + k:
            lhs = -sum(symp(initial(j, x, k[i]), k[i]) for j in I)
            rhs = sum(symp(terminal(j, x, k[i]), v[i]) for j in I)
            check(lhs == rhs, "sign of reciprocity in (32)")
        defect = sum(symp(terminal(j, z[i], k[i]), v[i]) for j in I) % p
        check(defect == (2 + t * t) * (2 - t) % p != 0, "terminal shape obstruction")
    print(
        "Four-site example: cubic sums vanish, obstruction to (30) is nonzero modulo 101."
    )


def order_test():
    # At the last active site a crossing to an earlier site forces bit 1.
    # All earlier weights then equal 1, regardless of intermediate flips.
    count = 0
    for n in range(2, 6):
        pairs = list(combinations(range(n), 2))
        for mask in range(1 << (len(pairs) + n)):
            bits = [(mask >> i) & 1 for i in range(n)]
            before = [[0] * n for _ in range(n)]
            for h, (i, j) in enumerate(pairs):
                before[j][i] = (mask >> (n + h)) & 1

            def r(i, j):
                return bits[i] - before[j][i]

            crossing = [(i, j) for i, j in pairs if r(i, j) * r(j, i)]
            if not crossing:
                continue
            t = max(j for i, j in crossing)
            check(all(r(t, h) == 1 for h in range(t)), "last active weights")
            count += 1
    check(count == 28968, "crossing assignments")
    print(f"Last-site weight test passed for {count} crossing patterns.")


class Poly:
    """Small exact Laurent ring on named indeterminates, for local identities."""

    names = "abcdefghijklmnpqrstuvwxyzK"
    zero = (0,) * len(names)

    def __init__(self, value=0):
        if isinstance(value, Poly):
            self.terms = value.terms
        elif isinstance(value, dict):
            self.terms = {m: a for m, a in value.items() if a}
        elif isinstance(value, str):
            n = self.names.index(value)
            self.terms = {self.zero[:n] + (1,) + self.zero[n + 1 :]: 1}
        else:
            self.terms = {self.zero: Q(value)} if value else {}

    def __add__(self, other):
        result = dict(self.terms)
        for m, a in Poly(other).terms.items():
            result[m] = result.get(m, 0) + a
        return Poly(result)

    __radd__ = __add__

    def __mul__(self, other):
        result = {}
        other = Poly(other)
        for m, a in self.terms.items():
            for n, b in other.terms.items():
                powers = tuple(i + j for i, j in zip(m, n))
                result[powers] = result.get(powers, 0) + a * b
        return Poly(result)

    __rmul__ = __mul__

    def __neg__(self):
        return self * -1

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return (-self) + other

    def __pow__(self, n):
        if n < 0:
            ((m, a),) = self.terms.items()
            return Poly({tuple(i * n for i in m): Q(a) ** n})
        result = Poly(1)
        for _ in range(n):
            result = result * self
        return result

    def derivative(self, field):
        out = Poly()
        for name, coefficient in field.items():
            index = self.names.index(name)
            for m, a in self.terms.items():
                if m[index]:
                    powers = m[:index] + (m[index] - 1,) + m[index + 1 :]
                    out += Poly({powers: a * m[index]}) * coefficient
        return out

    def on_unit_circle(self):
        # Reduce c^2 by 1-s^2, called only after clearing Laurent poles.
        i = self.names.index("c")
        out = Poly()
        for m, a in self.terms.items():
            check(m[i] >= 0 and m[self.names.index("s")] >= 0, "uncleared angle poles")
            powers = m[:i] + (m[i] % 2,) + m[i + 1 :]
            out += Poly({powers: a}) * (1 - Poly("s") ** 2) ** (m[i] // 2)
        return out

    def vanish(self, label):
        if self.terms:
            raise ArithmeticError(f"{label}: {self.terms}")


def angular_tests():
    # In Section 7 use squared cosines, without choosing square roots.
    x, y, a, b, t = map(Poly, "xyabt")
    h = (a * a + b * b) * (1 - x * x - y * y) + (a * x + b * y) ** 2
    h.derivative(dict(x=a, y=b)).vanish("angular first integral")
    s = 1 - x * x - y * y
    ds = s.derivative(dict(x=a, y=b))
    dds = ds.derivative(dict(x=a, y=b))
    (ds + 2 * (x * a + y * b)).vanish("angular derivative")
    (dds + 2 * (a * a + b * b)).vanish("angular second derivative")
    h_terminal = (t * t * (a * a + b * b)) * (t * t * s) + (
        t * t * (a * x + b * y)
    ) ** 2
    for bit in (0, 1):
        sign = 1 - 2 * bit
        (sign * t**4 * h - (1 - bit - bit) * h_terminal).vanish("coefficient flip")
    print("Angular derivatives and substituted flip identities for both bits checked.")


def plane_branch_tests():
    # Extract the first two coefficients of the initial form in (47).
    def multiply(a, b):
        out = [Q(0)] * (len(a) + len(b) - 1)
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                out[i + j] += x * y
        return out

    def power(n, slope):
        out = [Q(1)]
        for _ in range(n):
            out = multiply(out, [1, slope])
        return out

    count = 0
    for p in range(2, 10):
        for s in range(1, p):
            if gcd(p, s) != 1:
                continue
            r = Q(p, s)
            for l, h, cs in [(0, 0, [1]), (1, 3, [1, 1]), (2, 1, [1, 3, -2])]:
                P = multiply(power(l, 1), power(h, r))
                for c in cs:
                    L = power(s, r) + [0] * (p - s)
                    P = multiply(P, [x - c * y for x, y in zip(L, power(p, 1))])
                m = cs.count(1)
                A = l + r * h + p * len(cs)
                check(not any(P[: 2 * m]) and P[2 * m], "leading branch multiplicity")
                check(
                    (P + [Q(0)])[2 * m + 1] / P[2 * m] == A - m * (2 * r + 2) / 3,
                    "branch coefficient comparison",
                )
                count += 1
            for z in map(Q, (2, 3, 7)):

                def L(z):
                    return 1 + r * (z - 1)

                def reflected(tau):
                    return 1 - (z - 1) / (1 + tau * (z - 1))

                check(reflected(1) == 1 / z, "simple transverse branch")
                check(L(reflected(r)) * L(z) == 1, "metric tangency")
                check(1 / reflected(2) == 2 - 1 / z, "quadratic order")
                zz = reflected(r + 1)
                check(zz * z == L(z) * L(zz), "crossing of metric lines")
    print(f"Dual plane branch comparisons verified for {count} initial forms.")


def small_degree_tests():
    a, b, t, p, q, u, v = map(Poly, "abtpquv")
    disc = lambda l, r: 4 * l**3 - 27 * r**2
    (
        disc(6 * t**2 - a, t**3 - (6 * t**2 - a) * t)
        - (3 * t**2 - a) ** 2 * (21 * t**2 - 4 * a)
    ).vanish("ordinary flex")
    denom = 2 * a - 3 * t**2
    (4 * 3 * a * t**2 - 3 * t**2 * denom - 3 * t**2 * (2 * a + 3 * t**2)).vanish(
        "infinite flex"
    )
    # Multiplication by u t^2+v a in the basis 1,t,t^2 for t^3=a t+b.
    mat = ((v * a, u * b, 0), (0, (v + u) * a, u * b), (u, 0, (v + u) * a))
    det = sum(
        ((-1) ** sum(perm[i] > perm[j] for i, j in combinations(range(3), 2)))
        * mat[0][perm[0]]
        * mat[1][perm[1]]
        * mat[2][perm[2]]
        for perm in permutations(range(3))
    )
    (det - u**3 * b**2 - v * (u + v) ** 2 * a**3).vanish("cubic determinant")
    level = p * p + p * q + q * q
    (
        disc(level, p**3 - level * p)
        - (p - q) ** 2 * (2 * p + q) ** 2 * (2 * q + p) ** 2
    ).vanish("three roots")

    # Check coprimality of the binary factors with an independent resultant.
    def resultant(f, g):
        x, y, z = f
        j, k, l = g
        return (x * l - z * j) ** 2 - (x * k - y * j) * (y * l - z * k)

    ordinary = [(17, -4, -4), (-4, -4, 17)]
    infinite = [(5, 2, 2), (2, 2, 5), (-1, 2, 2), (2, 2, -1)]
    for family in (ordinary, infinite):
        check(all(y * y != 4 * x * z for x, y, z in family), "multiple root")
        check(
            all(resultant(f, g) != 0 for f, g in combinations(family, 2)), "shared root"
        )
    # Residual quartic at an ordinary generic tangent, after removing its double root.
    R = (u - t) ** 2 * (t**3 * u**2 + (b * t + 2) * u + t)
    (
        R
        - t**3 * (1 + b * u + u**4)
        - (b * t + 2 - 2 * t**4) * u**3
        - (t**5 - 2 * b * t**2 - 3 * t) * u**2
    ).vanish("tangent quartic through triple point")
    print("Cubic norm, ordered quartic, flex and singular-pencil identities verified.")


def quadric_tests():
    # Homogeneous coordinates. The diagonal models include a passive
    # variable in the kernel, and both possible active metrics.
    count = 0
    params = [Q(-3, 2), Q(-2, 3), Q(-1, 6), Q(0), Q(1, 4), Q(5, 3)]
    for kind in ("ellipse", "sphere", "circle", "parabola", "cylinder"):
        flat = kind in ("circle", "parabola", "ellipse", "cylinder")
        metric = (1, 1, 1, 0) if kind == "cylinder" else (1, 1, int(not flat))

        def B(X, shift=Q(0)):
            x, y, t = X[0], X[1], X[-1]
            if kind == "parabola":
                # Invert the shifted dual matrix [[1+s,0,0],[0,s,-2],[0,-2,0]].
                return (x / (1 + shift), -t / 2, -y / 2 - shift * t / 4)
            ry = Q(1) if kind == "circle" else Q(1, 4)
            middle = (Q(0),) if kind == "cylinder" else ()
            return (
                (x / (1 + shift), y / (ry + shift))
                + middle
                + (t / (metric[-1] * shift - 1),)
            )

        def point(a):
            if kind == "parabola":
                return (a, a * a, Q(1))
            scale = Q(2) if kind == "circle" else Q(1)
            middle = (a**3,) if kind == "cylinder" else ()
            return (
                ((1 - a * a) / (1 + a * a), scale * a / (1 + a * a)) + middle + (Q(1),)
            )

        def paired(X, P, shift=Q(0)):
            return dot(X, B(P, shift))

        def disc(X, P, shift):
            return paired(X, P, shift) ** 2 - paired(X, X, shift) * paired(P, P, shift)

        def step(X, P):
            K = tuple(i * j for i, j in zip(metric, B(P)))
            D, E, L, N = paired(P, K), paired(K, K), paired(X, P), paired(X, K)
            check(D != 0, "nonisotropic normal")
            return add(
                add(X, scale(-2 * L / D, K)), scale(2 * E * L / (D * D) - 2 * N / D, P)
            )

        for a, b in permutations(params, 2):
            X, P = point(a), point(b)
            Y = step(X, P)
            check(all(paired(Z, Z) == 0 for Z in (X, P, Y)), "quadric contact")
            check(step(Y, P) == X and step(P, P) == scale(-1, P), "quadric reversal")
            check(paired(Y, P) == -paired(X, P) != 0, "signed pairing")
            for shift in (Q(1, 3), Q(2), Q(-1, 7)):
                check(disc(Y, P, shift) == disc(X, P, shift), "confocal transport")
            if kind == "circle":
                check(Y[-1] == -X[-1], "proportional factors in (52)")
            if kind == "parabola" and 1 + 4 * a * b:
                k = 2 * (1 + 2 * a * a + 2 * b * b) / (1 + 4 * a * b)
                check(Y == scale(Y[-1], point(k * b - a)), "parabola recurrence")
            count += 1
    print(
        f"Ordered quadric advance, reversal and confocal transport verified for {count} chords."
    )


def signed_word_test():
    # Concentric spheres. The choice s is the incidence dot product.
    # The radii squared are |foot|^2+s^2. A run and the reversed
    # choices in the same label order close with nonzero signed legs.
    v0 = (Q(2, 3), Q(2, 3), Q(-1, 3))
    p0 = (Q(1, 3), Q(-2, 3), Q(-2, 3))
    check(dot(v0, v0) == dot(p0, p0) == 1 and dot(v0, p0) == 0, "unit start")
    for a, b in permutations((Q(1, 2), Q(2, 3), Q(1), Q(2), Q(4)), 2):
        v, p = v0, p0
        action = 0
        word = (a, b, -a, -b)
        for s in word:
            X = add(p, scale(s, v))
            check(dot(X, X) == 1 + s * s and dot(v, X) == s, "signed hit")
            w = add(v, scale(-2 * s / dot(X, X), X))
            action += dot(v, X) - dot(w, X)
            v, p = w, add(X, scale(s, w))
        legs = [word[j - 1] + word[j] for j in range(4)]
        check(all(legs) and sum(legs) == action == 0, "signed action")
        check((v, p) == (v0, p0), "oriented ray closure")
    print(
        "Twenty signed four-step returns verified with zero action and nonzero flights."
    )


def counting_test():
    # Cube of side pi. Frequency cutoff is on k, not k^2.
    # Check the two signs against direct integer counts and an
    # independent closed-orthant decomposition at four radii.
    target = 3 * pi / 8
    for R in (64, 128, 256, 512):

        def count(start):
            return sum(
                1 - start + isqrt(R * R - i * i - j * j)
                for i in range(start, R + 1)
                for j in range(start, 1 + isqrt(R * R - i * i))
            )

        direct, neumann = count(1), count(0)
        face = sum(isqrt(R * R - i * i) for i in range(1, R + 1))
        check(neumann - direct == 3 * face + 3 * R + 1, "cube strata")
        residuals = tuple((n - pi * R**3 / 6) / R**2 for n in (direct, neumann))
        check(
            max(abs(residuals[0] + target), abs(residuals[1] - target)) < 0.02,
            "finite cube coefficient control",
        )
    print(
        f"Cube R={R}: normalized remainders {residuals[0]:.6f}, {residuals[1]:.6f}"
        f" (predicted limits {-target:.6f}, {target:.6f})."
    )


def frame_tests():
    k, w, h, K, z, c, s = map(Poly, "kwhKzcs")

    def commute(P, T, N):
        return (
            P.derivative(N).derivative(T)
            - P.derivative(T).derivative(N)
            + k * P.derivative(T)
            + w * P.derivative(N)
        )

    def propagation(F, T, N):
        U = {j: c * T.get(j, 0) + s * N.get(j, 0) for j in set(T) | set(N)}
        U.update(c=s * (c * k + s * w), s=-c * (c * k + s * w))
        return ((F.derivative(U) - F * F - K) * c**2 * s**2).on_unit_circle()

    T = dict(k=-3 * k * w, w=z, z=-2 * w * (2 * K + 2 * k * k + 2 * w * w + 3 * z))
    N = dict(k=z + k * k + w * w + K, w=3 * k * w)
    propagation(k * s**-1 - w * c**-1, T, N).vanish("two directions")
    commute(k, T, N).vanish("two directions commutator")
    p = K + k * k - 3 * w * w - 3 * z
    q = 3 * w * (2 * K + k * k + 2 * w * w + 2 * z)
    (p.derivative(T) - 2 * q).vanish("conic symmetric square")

    # X=k^(-1/3)P. Differentiate using (P,t,n) and logarithmic derivative w.
    def arc(x):
        a, b, d = x
        return (
            a.derivative(T) + w * a - K * b,
            b.derivative(T) + w * b + a - k * d,
            d.derivative(T) + w * d + k * b,
        )

    X0 = (Poly(1), Poly(), Poly())
    X1 = arc(X0)
    X3 = arc(arc(X1))
    for i in range(3):
        (X3[i] + p * X1[i] + q * X0[i]).vanish("conic lift")
    T = dict(k=k * (2 * h - w), h=h * (h + w), w=-w * (h + w))
    N = dict(k=k * k + K - h * w, h=-h * k, w=k * w)
    propagation(k * s**-1 + h * c, T, N).vanish("one direction")
    commute(h, T, N).vanish("nonzero h commutator")
    C = -2 * ((h - w) * (K - h * w) - 3 * h * k * k)
    (commute(k, T, N) - C).vanish("one-direction obstruction")
    (C.derivative(N) - k * C - 16 * k * h * (K - h * w)).vanish(
        "derivative obstruction"
    )
    T = dict(k=-k * w, w=-w * w)
    N = dict(k=k * k + K, w=k * w - 2 * K * w * k**-1)
    commute(k, T, N).vanish("zero h commutator")
    (commute(w, T, N) + 6 * K * w * w * k**-1).vanish("spherical obstruction")
    a, x = map(Poly, "ax")
    ((1 + a * x) - (1 - a * x) - 2 * a * x).vanish("offset ratio")
    print(
        "Frame propagation, curvature commutators and projective conic ODE verified exactly."
    )


def descent_example():
    """The four signed sums and the invariant-line obstruction in Section 17.1."""
    # Exponent parity for y1^2, y2^2 and (y1 y2)^(-2) in C(x1,x2).
    vectors = ((1, 0), (0, 1), (1, 1))
    check(tuple(a ^ b for a, b in zip(*vectors[:2])) == vectors[2], "triangle")
    signs = [(a, b, a * b) for a, b in product((-1, 1), repeat=2)]
    actions = set()
    for perm in permutations(range(3)):
        for flip in signs:
            actions.add(
                tuple(
                    signs.index(tuple(flip[i] * row[perm[i]] for i in range(3)))
                    for row in signs
                )
            )
    check(len(actions) == 24 and sum(g[0] == 0 for g in actions) == 6, "signed sums")
    for i in range(3):
        check(
            {vectors[p[i]] for p in permutations(range(3))} == set(vectors),
            "no invariant line",
        )
    x, y = map(Poly, "xy")
    z = x**-1 * y**-1
    t = x + y + z
    q = (t * t - x * x - y * y - z * z) * Q(1, 2)
    (x * (x * x + q) - t * x * x - 1).vanish("one marked root")
    print(
        "Descent example: signed permutations, parity orbits and marked-root identity checked."
    )


def main():
    for test in (
        flights_and_pencils,
        rank_patterns,
        order_checks,
        tensor_models,
        shape_checks,
        switch_check,
        odd_twist,
        determinant_signs,
        isotropic_series,
    ):
        print(test.__name__, test())
    descent_example()
    pencil_test()
    interval_test()
    angular_tests()
    terminal_test()
    order_test()
    plane_branch_tests()
    small_degree_tests()
    quadric_tests()
    signed_word_test()
    frame_tests()
    counting_test()
    rank_tests()

    print("PASS. Finite tests only.")


if __name__ == "__main__":
    main()
