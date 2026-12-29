"""Finite permutation, trace, and matrix checks for the ranked cycle law."""
import os

for thread_var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                   "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[thread_var] = "1"

from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import factorial, prod
import numpy as np

if not __debug__:
    raise RuntimeError("Run the checks without -O")

WEIGHTS = (F(1, 3), F(1, 2), F(1), F(5, 4), F(2), F(3), F(7, 2))


def compose(p, q):
    return tuple(p[i] for i in q)


def cycles(p):
    seen = set()
    cs = []
    for x in range(len(p)):
        if x not in seen:
            a = []
            y = x
            while y not in seen:
                seen.add(y)
                a.append(y)
                y = p[y]
            cs.append(tuple(a))
    return cs


def swap(n, i, j):
    return tuple(j if x == i else i if x == j else x for x in range(n))


def dist(n, gates):
    out = {tuple(range(n)): F(1)}
    for i, j, a in gates:
        t = swap(n, i, j)
        new = defaultdict(F)
        for p, w in out.items():
            new[p] += w * (1 - a)
            new[compose(t, p)] += w * a
        out = dict(new)
    assert sum(out.values()) == 1
    return out


def rising(x, n):
    return prod(x + i for i in range(n))


def check_ewens():
    for n in range(2, 8):
        facts = [(len(cs), int(any(0 in c and 1 in c for c in cs)))
                 for cs in map(cycles, permutations(range(n)))]
        for a in WEIGHTS:
            Z = rising(a, n)
            assert sum(a**c for c, _ in facts) == Z
            assert sum(a**c for c, hit in facts if hit) * (1+a) == Z
            # Under Ewens(a) the split and merge fluxes match for ratio a.
            assert a * sum(a**c for c, hit in facts if hit) == sum(
                a**c for c, hit in facts if not hit)
    for theta in WEIGHTS:
        a = 1 / theta
        p4 = F(6) / rising(a+1, 3)
        p22_distinct = a / rising(a+1, 3)
        drift = 2 * p22_distinct - theta * p4 / 3
        assert (drift == 0) == (theta == 1)
    print("PASS  Ewens counts through 7 labels and reciprocal drift")


def check_surgery():
    # Full-support nonuniform heat-like word on four sites, one spectator.
    gates = [(0, 1, F(1, 3)), (1, 2, F(2, 5)), (2, 3, F(1, 4))]
    early = dist(4, gates * 4)
    assert len(early) == 24
    later = (1, 4, 0, 2, 3)
    for k in (2, 3, 4):
        marks = tuple(range(k))
        rewires = [t + tuple(range(k, 4)) for t in permutations(marks)]
        for theta in WEIGHTS:
            lhs, rhs = defaultdict(F), defaultdict(F)
            for g, p in early.items():
                pi = compose(later, g + (4,))
                orig = cycles(pi)
                K = sum(any(x < k for x in c) for c in orig)
                # The set of inverse rewires is the same subgroup.
                R = sum(early[compose(g, t)] for t in rewires) / p / factorial(k)
                lhs[pi] += p * theta**len(orig) * R
                sigma, lengths = [], [0] * k
                for i in marks:
                    y, distance = pi[i], 1
                    while y >= k:
                        y, distance = pi[y], distance + 1
                    sigma.append(y)
                    lengths[y] = distance
                untouched = [len(c) for c in orig if min(c) >= k]
                total = F(0)
                for t in rewires:
                    new = compose(pi, t + (4,))
                    pieces = cycles(compose(sigma, t[:k]))
                    outcome = [sum(lengths[x] for x in c) for c in pieces]
                    assert sorted(outcome + untouched) == sorted(map(len, cycles(new)))
                    delta = len(cycles(new)) - len(orig)
                    assert delta == len(pieces) - K
                    total += theta**delta
                    rhs[new] += p * theta**len(orig) * theta**delta / factorial(k)
                assert total == rising(theta, k) * theta**(-K)
            assert lhs == rhs
    print("PASS  local likelihood, effect on every outcome, and incoming pieces")


def check_color_and_fourier():
    # Direct basis trace for each permutation, including products with fixed points.
    n, a = 4, F(7, 9)
    f = (F(2), F(-4), F(-1), F(3))
    for N in (2, 3):
        for pi in permutations(range(n)):
            cs = cycles(pi)
            expression = F(0)
            for c in cs:
                l = len(c)
                v = np.array([float(f[i]) for i in c])
                circ = sum(f[c[s]] * f[c[(s+t) % l]] * a**t
                           for s in range(l) for t in range(l))
                outside = prod(N-1+a**len(d) for d in cs if d != c)
                expression += outside * circ
                freq = np.arange(l)
                kernel = (1-float(a)**l)/l * (
                    1/(1-float(a)*np.exp(2j*np.pi*freq/l))).real
                assert min(kernel) > 0
                assert abs(kernel @ abs(np.fft.fft(v))**2 - float(circ)) < 1e-10
            trace = F(0)
            for col in product(range(N), repeat=n):
                for j in range(n):
                    if col[j] != 0:
                        continue
                    middle = list(col)
                    middle[j] = 1
                    for i in range(n):
                        if middle[i] != 1:
                            continue
                        final = middle.copy()
                        final[i] = 0
                        if all(final[h] == col[pi[h]] for h in range(n)):
                            trace += f[i] * f[j] * a**final.count(1)
            assert trace == expression
    # A quantum heat operator on three sites. A single nonsymmetric word
    # need not be positive. Use a mirror-symmetric product of positive factors.
    half = [(0, 1, F(1, 4)), (1, 2, F(1, 3)), (0, 1, F(2, 5))]
    for N in (2, 3, 4):
        counts = defaultdict(F)
        heat = dist(3, half + half[::-1])
        normalizer = sum(p*N**len(cycles(pi)) for pi, p in heat.items())
        for i, j in combinations(range(3), 2):
            t = swap(3, i, j)
            same = sum(p*N**len(cycles(pi)) for pi,p in heat.items()
                       if any(i in a and j in a for a in cycles(pi)))/normalizer
            insert = sum(p*N**len(cycles(compose(pi,t))) for pi,p in heat.items())/normalizer
            assert insert == N*same + (1-same)/N
            assert insert <= 1 and same <= F(1, N+1)
        for pi, p in heat.items():
            for col in product(range(N), repeat=3):
                if all(col[i] == col[pi[i]] for i in range(3)):
                    nodes = tuple(col.count(j) for j in range(2, N))
                    counts[nodes, col.count(0) - col.count(1)] += p
        for other, d in list(counts):
            assert counts[other, d] == counts[other, -d]
            if d >= 0:
                assert counts[other, d] >= counts[other, d+2]
    print("PASS  exact color traces, Fourier diagonalization, swap bound and color grids")


def det(m):
    n = len(m)
    return sum((-1)**sum(p[i] > p[j] for i in range(n) for j in range(i+1, n))
               * prod(m[i][p[i]] for i in range(n))
               for p in permutations(range(n)))


def minor(m, rows, cols):
    return det([[m[i][j] for j in cols] for i in rows])


def row_matrix(p):
    return [[F(int(j == p[i])) for j in range(len(p))] for i in range(len(p))]


def next_pin(p, i, pins):
    y = p[i]
    while y not in pins:
        y = p[y]
    return y


def check_exposure():
    n = 4
    V = tuple(range(n))
    gates = [(0, 1, F(2, 7)), (2, 3, F(4, 9)), (1, 2, F(3, 8)),
             (2, 3, F(1, 5)), (0, 1, F(2, 5)), (0, 3, F(1, 4))]
    d = dist(n, gates)
    K = [[sum(p*int(pi[i] == j) for pi, p in d.items())
          for j in V] for i in V]
    for r in range(n+1):
        for I, J in product(combinations(V, r), repeat=2):
            assert minor(K, I, J) == sum(
                p * minor(row_matrix(pi), I, J) for pi, p in d.items())
    for assignment in product(range(3), repeat=n):
        E = {i for i, b in enumerate(assignment) if b == 1}
        T = {i for i, b in enumerate(assignment) if b == 2}
        if not T:
            continue
        P = E | T
        Q = sorted(set(V)-P)
        Iminus = [[int(i == j)-K[i][j] for j in V] for i in V]
        den = minor(Iminus, Q, Q)
        ZE = ZP = yes = hits = F(0)
        kernel = defaultdict(F)
        for pi, p in d.items():
            cs = list(map(set, cycles(pi)))
            e = p * 2**sum(not (c & E) for c in cs)
            b = p * 2**sum(not (c & P) for c in cs)
            ZE += e
            ZP += b
            nt = sum(next_pin(pi, i, P) in T for i in T)
            hits += b * nt
            if nt == len(T):
                yes += e
            if all(c & P for c in cs):
                for i in P:
                    kernel[i, next_pin(pi, i, P)] += p
        assert yes / ZE <= (2 * hits / (len(T)*ZP))**len(T)
        for i in P:
            assert sum(kernel[i, j] for j in P) == den
            for j in P:
                block = [[K[i][j]] + [K[i][r] for r in Q]]
                block += [[-K[r][j]] + [Iminus[r][s] for s in Q] for r in Q]
                assert kernel[i, j] == det(block)
    print("PASS  all minors, stopped kernels, and simultaneous tests on four wires")


def check_replica():
    # Verify the Laplacian coefficients on a small periodic 3D system.
    L, B, W = 9, 2, 4
    sites = list(product(range(L), repeat=3))
    n = len(sites)
    index = {x: i for i, x in enumerate(sites)}
    def box(x, side):
        return [index[tuple((a+b) % L for a, b in zip(x, off))]
                for off in product(range(side), repeat=3)]
    def bond_lap(side):
        pts = list(product(range(side), repeat=3))
        adj = np.array([[int(sum(abs(x-y) for x, y in zip(u, v)) == 1)
                         for v in pts] for u in pts], float)
        return np.diag(adj.sum(axis=1)) - adj
    def full_lap(s):
        return s**3*np.eye(s**3) - np.ones((s**3, s**3))
    c, const = 1., 96. * B**3 + 1
    Q = c*bond_lap(B) - B**-6 * full_lap(B)
    R = const * W**-6 * full_lap(W)
    local = {x: i for i, x in enumerate(product(range(W), repeat=3))}
    for origin in product(range(W-B+1), repeat=3):
        subset = [local[sites[t]] for t in box(origin, B)]
        R[np.ix_(subset, subset)] -= c / (W-B+1)**3 * bond_lap(B)
    for mat in (Q, R):
        assert np.linalg.eigvalsh(mat)[0] > -1e-10
        assert np.max(abs(mat.sum(axis=1))) < 1e-10
    static = np.zeros((n, n))
    for j, x in enumerate(sites):
        for axis in range(3):
            y = list(x)
            y[axis] = (y[axis]+1) % L
            i = index[tuple(y)]
            static[i,j] = static[j,i] = -c*(B-1)*B**2
    for mat, side, a, target in ((Q, B, -1., 1.), (R, W, 1., const)):
        rem = static.copy()
        for x in sites:
            I = box(x, side)
            rem[np.ix_(I, I)] += a*mat + target/side**6
        assert np.max(abs(rem - np.eye(n)*rem[0,0])) < 1e-10
    # Imaginary-direction generator and shared second tensor square.
    X = np.array([[0., 1.], [1., 0.]]) / 2
    Y = np.array([[0., -1j], [1j, 0.]]) / 2
    I = np.eye(2)
    for mat in (X, 1j*Y):
        assert np.max(abs(mat.imag)) == 0
        double = np.kron(mat, I) + np.kron(I, mat)
        rhs = np.kron(mat@mat, I)+np.kron(I, mat@mat)+2*np.kron(mat, mat)
        assert np.allclose(double@double, rhs)
        assert np.allclose(rhs, rhs.conj().T)
    print("PASS  Laplacian cancellation and shared replica signs")


def check_obstruction():
    # Label maps act right to left. Right multiplication by the four
    # switches is chronological execution in reverse list order.
    T, E = {0, 1}, {2, 3}
    P = T | E
    gate_order = (0, 2, 1, 3)
    terminal = (2, 3, 1, 0, 4)
    n, u = 5, 10
    ZE = ZP = hit = all_in = 0
    table = defaultdict(int)
    for bits in product((0, 1), repeat=4):
        g = tuple(range(5))
        for flag, site in zip(bits, gate_order):
            if flag:
                g = compose(g, swap(5, site, 4))
        pi = compose(terminal, g)
        cs = [set(c) for c in cycles(pi)]
        k = sum(next_pin(pi, x, P) in T for x in T)
        a = sum(c.isdisjoint(P) for c in cs)
        b = sum(c.isdisjoint(E) for c in cs)
        table[k, sum(bits), a, b] += 1
        p = u**(4-sum(bits))
        ZP += p*n**a
        ZE += p*n**b
        hit += k*p*n**a
        all_in += (k == 2)*p*n**b
    assert (ZP, ZE, hit, all_in) == (54641, 55625, 442, 25)
    assert F(all_in, ZE) > (n*F(hit, 2*ZP))**2
    assert table == {(0,0,1,1):1, (0,1,0,0):4, (1,2,0,0):2,
                     (0,2,0,0):2, (1,2,0,1):2, (1,3,0,1):4,
                     (2,4,0,2):1}
    # Compare direct two-stage path enumeration with the product rule.
    theta, p = 5, F(1, 21)
    matrix = [[F(0), F(0)] for _ in range(2)]
    both = F(0)
    z = 1+(theta-1)*(1-p)**4
    for g, weight in dist(5, [(x,4,p) for x in reversed(gate_order)]).items():
        factor = weight * theta**(g[4] == 4) / z
        targets = [next_pin(g, x, P) for x in range(2)]
        both += factor * (set(targets) == E)
        for i, t in enumerate(targets):
            if t in E:
                matrix[i][t-2] += factor
    assert both == p**4/z
    assert both > max(map(sum, matrix))**2
    stages = []
    for l in range(2):
        stages.extend((2*l+x, 6+l, p) for x in reversed(gate_order))
    mat2 = [[F(0), F(0)] for _ in range(2)]
    two = total = F(0)
    for g, weight in dist(8, stages).items():
        c = sum(set(a).isdisjoint(range(6)) for a in cycles(g))
        factor = weight * theta**c / z**2
        total += factor
        targets = [next_pin(g, x, set(range(6))) for x in range(2)]
        two += factor * (set(targets) == {4, 5})
        for i, t in enumerate(targets):
            if t >= 4:
                mat2[i][t-4] += factor
    assert total == 1 and two == both**2
    for i, j in product(range(2), repeat=2):
        assert mat2[i][j] == sum(matrix[i][h]*matrix[h][j] for h in range(2))
    print("PASS  weight-five failure on five wires and two-stage amplification")


if __name__ == "__main__":
    check_ewens()
    check_surgery()
    check_color_and_fourier()
    check_exposure()
    check_replica()
    check_obstruction()
    print("All finite checks passed. Analytic limit estimates are outside this script.")

