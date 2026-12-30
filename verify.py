"""Finite permutation, trace, and matrix checks for the ranked cycle law."""
import os

for thread_var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                   "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[thread_var] = "1"

from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import comb, factorial, prod
from pathlib import Path
import re
import numpy as np

if not __debug__:
    raise RuntimeError("Run the checks without -O")

WEIGHTS = (F(1, 3), F(1, 2), F(1), F(5, 4), F(2), F(3), F(7, 2))


def check_source():
    """Static checks for the single-file article and its inline bibliography."""
    source = Path(__file__).with_name("main.tex").read_text(encoding="ascii")
    source = re.sub(r"(?<!\\)%[^\n]*", "", source)
    assert "hypertexnames=false" in source
    assert not re.search(r"\\(?:color|textcolor)\b|tcolorbox", source)
    tokens = re.compile(r"\\(?:begin|end)\{[^{}]+\}|\\[a-zA-Z]+|\\.|[{}$]")
    stack = []
    environments = 0
    for match in tokens.finditer(source):
        token = match.group()
        if token.startswith(r"\begin{"):
            stack.append(token.replace("begin", "end", 1))
            environments += 1
        elif token == "{" or token == r"\[":
            stack.append("}" if token == "{" else r"\]")
        elif token == "$" and (not stack or stack[-1] != "$"):
            stack.append("$")
        elif token in ("}", "$", r"\]") or token.startswith(r"\end{"):
            assert stack and stack.pop() == token, (token, match.start())
    assert not stack, stack
    labels = re.findall(r"\\label\{([^}]+)\}", source)
    refs = re.findall(r"\\(?:eq)?ref\{([^}]+)\}", source)
    items = re.findall(r"\\bibitem\{([^}]+)\}", source)
    cited = re.findall(r"\\cite(?:\[[^\]]*\])?\{([^}]+)\}", source)
    keys = {k.strip() for group in cited for k in group.split(",")}
    assert len(set(labels)) == len(labels) and set(refs) <= set(labels)
    assert len(set(items)) == len(items) and keys == set(items)
    print(f"PASS  ASCII LaTeX, balanced groups, math and {environments} environments, "
          f"{len(refs)} references and {len(items)} bibliography entries")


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


def check_signs():
    # Prefixes are the midpoints of the equal binary intervals in [-1,1].
    for n in range(1, 11):
        den = 2**n
        sums = sorted(sum(e << i for i, e in enumerate(signs))
                      for signs in product((-1, 1), repeat=n))
        assert sums == list(range(1-den, den, 2))
        for j in (2, 3):
            prefix = sum(F(1, 2**(i*j)) for i in range(1, n+1))
            assert prefix / (1-F(1, den**j)) == F(1, 2**j-1)
    for j, expected in ((2, F(1, 3)), (3, F(1, 6))):
        # Beta(1,2) first break and the probability of one Ewens cycle.
        moment = F(2, (j+1)*(j+2)) / (1-F(2, j+2))
        assert moment == F(2*factorial(j-1), rising(2, j)) == expected
    for n in range(1, 8):
        # Each signed coloring has unit unnormalized weight for Ewens(2).
        counts = [0]*(n+1)
        for pi in permutations(range(n)):
            lengths = list(map(len, cycles(pi)))
            for choices in product((0, 1), repeat=len(lengths)):
                counts[sum(a*b for a, b in zip(choices, lengths))] += 1
        assert counts == [factorial(n)]*(n+1)
    print("PASS  binary sign grids, uniform Ewens(2) coloring and the third-moment gap")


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
                sigma, incoming = [], [None] * k
                for i in marks:
                    y, segment = pi[i], []
                    while y >= k:
                        segment.append(y)
                        y = pi[y]
                    sigma.append(y)
                    incoming[y] = tuple(segment + [y])
                untouched = [c for c in orig if min(c) >= k]
                total = F(0)
                for t in rewires:
                    new = compose(pi, t + (4,))
                    pieces = cycles(compose(sigma, t[:k]))
                    # Check the actual sets, hence their weights for every observation box.
                    outcome = [tuple(y for x in c for y in incoming[x]) for c in pieces]
                    assert sorted(map(sorted, outcome + untouched)) == sorted(map(sorted, cycles(new)))
                    delta = len(cycles(new)) - len(orig)
                    assert delta == len(pieces) - K
                    total += theta**delta
                    rhs[new] += p * theta**len(orig) * theta**delta / factorial(k)
                assert total == rising(theta, k) * theta**(-K)
            assert lhs == rhs
    print("PASS  local likelihood, incoming pieces and full reconnected site sets")


def check_field_commutators():
    def comm(a, b):
        return a @ b - b @ a

    for n in range(2, 7):
        eye = np.eye(n, dtype=np.int64)
        p = np.eye(n*n, dtype=np.int64)[np.arange(n*n).reshape(n, n).T.ravel()]
        f = np.outer(eye[0], eye[1])
        x, y = np.kron(f, eye), np.kron(eye, f)
        i, j = x @ x.T, x.T @ x
        u, v = y @ y.T, y.T @ y
        assert not comm(p, x+y).any()
        assert np.array_equal(comm(j+v, x), -x)
        assert np.array_equal(comm(comm(j+v, x), x.T), j-i)
        diagonal = comm(comm(p, x), x.T)
        assert np.array_equal(diagonal, p @ i + j @ p - i @ v - j @ u)
        assert np.array_equal(comm(comm(p, y), y.T), p @ diagonal @ p)
        assert np.array_equal(comm(comm(p, x), y.T), -p @ diagonal @ p)
    print("PASS  integer field and bond double commutators for 2 through 6 colors")


def check_slow_rotations():
    # Exact frequency separation and a numerical test on every matrix unit.
    for n in range(2, 7):
        k = 3
        r = k*n*n + 1
        frequencies = set()
        for i, j, a, b in product(range(n), repeat=4):
            m = i-j+n*(a-b)
            assert (m == 0) == (i == j and a == b)
            assert abs(m) <= n*n-1
            frequencies.add(m)
        for m in frequencies - {0}:
            assert len({m*p % r for p in range(1, k+1)}) == k
        grid = np.arange(n)
        fourier = np.exp(2j*np.pi*np.outer(grid, grid)/n)/np.sqrt(n)
        phase = np.exp(2j*np.pi*np.outer(np.arange(r), grid)/r)
        rotations = phase[:, :, None]*fourier[None, :, :]*(phase**n)[:, None, :]
        mean = np.einsum("sia,sjb->ijab", rotations.conj(), rotations)/r
        eye = np.eye(n)
        assert np.max(abs(mean-np.einsum("ij,ab->ijab", eye, eye)/n)) < 1.e-12
    print("PASS  integer twist frequencies and averaged matrix units through six colors")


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
        # Cutting the terminal cycle after each active site predicts all
        # reduced cycles, including the identity when all four switches fire.
        active = {x for x, flag in zip(gate_order, bits) if flag}
        order = (0, 2, 1, 3)
        cuts = [x for x in order if x in active]
        reduced = list(terminal[:4])
        for i, x in enumerate(cuts):
            reduced[x] = terminal[cuts[i-1]]
        assert tuple(reduced) == tuple(next_pin(pi, x, P) for x in range(4))
        assert a == int(not active)
        assert b == a + sum(x in active and reduced[x] == x for x in T)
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


def require(value, message):
    if not value:
        raise AssertionError(message)


def near(x, y, eps=1e-10):
    if not np.allclose(x, y, rtol=eps, atol=eps):
        raise AssertionError((x, y))


def budget():
    a, k, lam, alpha, cut = map(F, (".96", ".94", "1.12", "1.20", ".40"))
    tilt, penalty, h = map(F, (".96", "1.02", "1.01"))
    margins = {
        "seed pressure": lam - F("1.03") - F(".04") * (1 + lam),
        "seed oscillation": 2 - 2 * F(".97"),
        "seed rate": F(".97") - k,
        "seed minimum width": a - F(".9"),
        "joint growth": alpha - lam,
        "probability": lam - k,
        "poor sites": a*k - F(".72"),
        "large list": (a+F(".68"))*k - 1,
        "exceptional arrays": F(".5") - max(1-a*k, 3*(1/k-a)),
        "weight extension": F(".58") - F(".5"),
        "exception penalty": F("1.9") - lam,
        "small deletions": 2 - alpha - cut*(3-alpha),
        "encoding": k - (1-cut)*alpha,
        "tilted counts": alpha - cut*(alpha-k) - tilt,
        "coarse perimeter": F("3.8")+F(".5")*(2-alpha)-4,
        "fine perimeter": 8*(2-alpha)-4,
        "vertical chains": 4-F("3.8"),
        "coarse chains": 4-F("1.5"),
        "tilt": tilt-k,
        "spurious failures": 2-tilt-penalty,
        "entropy to currents": 2-h-max(tilt, 3-2*penalty),
        "quadratic pressure": h-1,
        "symbol replacement": penalty-1,
    }
    for name, val in margins.items():
        require(val > 0, (name, val))
    print(f"{len(margins)} strict rational margins, minimum {min(margins.values())}")


def angular():
    def project(directions, vector):
        return np.einsum("ij,j->i", directions, vector)

    rng = np.random.default_rng(339)
    a = np.array([0.,0.,1.])
    phi = 2*np.pi*np.arange(256)/256
    es = np.array([np.cos(phi),np.sin(phi),np.zeros_like(phi)]).T
    ts = np.cross(a, es)
    v = a + 1j*es
    for _ in range(24):
        x, y = rng.uniform(-.08,.08,(2,3)) + [.0,.0,.6]
        vx, vy = project(v, x), project(v, y)
        assert min(abs(vx).min(), abs(vy).min()) > .5
        dx = project(ts, x)/vx
        dy = project(ts, y)/vy
        near(dy-dx, 1j*project(v, np.cross(x, y))/(vx*vy))
        near(np.mean(dx[:,None]*ts,axis=0), (x-a*(a@x))/(np.linalg.norm(x)+a@x))
        # Test the common real direction trick on a polynomial multiplier.
        e = es[rng.integers(len(es))]
        u = a+1j*e
        z = np.exp(1j*phi)
        c = .04
        xi = a*np.cos(phi[:,None]/2) + e*np.sin(phi[:,None]/2)
        r = np.exp(1j*phi/2)
        X = 2*r*project(xi, x)-c*z
        Y = 2*r*project(xi, y)-c*z
        near(np.mean((2*r*X**2*Y**3)[:,None]*xi,axis=0),u*(u@x)**2*(u@y)**3)
    print("24 angular, stereographic and real-direction quadrature checks")


def singular_weights():
    # Evaluate the slab polynomial independently of its removable quotient.
    def p(w):
        return 1 - (1 - w/2)**3

    def divp(w):
        return F(3,2)-F(3,4)*w+F(1,8)*w*w

    values = tuple(map(F, (0, 1, 2, -1)))
    orders = tuple(permutations(range(3)))
    cases = 0
    for w, z in product(values, repeat=2):
        a, b = p(w), p(z)
        dw, dz = divp(w), divp(z)
        require(dw == (a/w if w else F(3, 2)), ("slab quotient", w))
        require(dz == (b/z if z else F(3, 2)), ("slab quotient", z))

        # Average X_i times the preceding (1-X_j) factors over all six orders.
        # The two unit slabs make the normalization exactly one.
        X = a*b
        slabs = (X, F(1), F(1))
        weights = [F(0)]*3
        for order in orders:
            remaining = F(1)
            for i in order:
                weights[i] += remaining*slabs[i]
                remaining *= 1-slabs[i]
        weights = [weight/len(orders) for weight in weights]
        require(sum(weights) == 1, "normalization")
        require(weights == [X/3, (3-X)/6, (3-X)/6], "slab order average")
        require(w*z*dw*dz/3 == weights[0], "singularity removal")
        for s, t in product(range(-1, 2), repeat=2):
            require(dw*dz*(t*w-s*z)/3 == t*a*dz/3 - s*b*dw/3,
                    ("canceled step", w, z, s, t))
            cases += 1
    require(cases == 144, "slab case count")
    print(f"{cases} exact canceled slab-step identities, including zero chart denominators")


def shell_and_words():
    a = F(1)
    for step in range(6):
        scale = (2-a)/4
        # Surface matching, angular changes, and interpolation in depth
        exponents = (2-2*scale, a+2*scale, 2+2*scale-4*scale, 2-2*scale)
        assert set(exponents) == {1+a/2} and 0 < 2*scale < 1
        a = a/2 + F(1,200)
    assert a < F(3,100)
    for d in range(1,33):
        for k in range(d+1):
            assert sum((-1)**(j-1)*comb(d+1,j)*j**k for j in range(1,d+2)) == int(k == 0)
    for N in (3,4):
        for k in range(1,7):
            for state in product(range(N),repeat=k+1):
                v=list(state)
                for x in [*range(k),*range(k-2,-1,-1)]:
                    v[x],v[x+1]=v[x+1],v[x]
                assert v == [state[-1], *state[1:-1],state[0]]
    print('PASS  six surface exponents, paths through six edges and extrapolation through degree 32')


def weighted_trace():
    # Direct trace with the diagonal coefficient in the spin-flip test.
    n,a=4,F(6,7)
    for N in (3,4,5):
        h=[1,1,-2]+[0]*(N-3)
        for pi in permutations(range(n)):
            cs=cycles(pi)
            for box in ({0},{0,2},{1,2,3}):
                g=[F(int(x in box),len(box)) for x in range(n)]
                def coeff(col):
                    d=sum(h[x] for x in col)
                    e=sum(w*h[x] for w,x in zip(g,col))
                    return [(d*w-e)/n for w in g]
                exact=0
                for col in product(range(N),repeat=n):
                    # T* converts 0 to 1. T converts 1 to 0.
                    for j in range(n):
                        if col[j] != 0:
                            continue
                        mid=list(col)
                        mid[j]=1
                        for i in range(n):
                            if mid[i] != 1:
                                continue
                            end=mid.copy()
                            end[i]=0
                            if all(end[x]==col[pi[x]] for x in range(n)):
                                f=coeff(col)
                                exact+=a**end.count(1)*f[i]*f[j]
                via_cycles=0
                for c in cs:
                    rest=[d for d in cs if d!=c]
                    for labels in product(range(N),repeat=len(rest)):
                        col=[0]*n
                        for d,j in zip(rest,labels):
                            for x in d:
                                col[x]=j
                        f=coeff(col)
                        l=len(c)
                        via_cycles+=a**col.count(1)*sum(
                            a**t*f[c[s]]*f[c[(s+t)%l]] for t in range(l) for s in range(l))
                assert exact==via_cycles
    print('PASS  216 exact H-dependent cycle traces, including coincidences and the outside field')


def wedge():
    x=[F(5,9),F(1,6),F(1,9),F(1,9)]
    y=[F(1,8),F(3,8),F(1,4),F(1,4)]
    j=sum((x[i]*y[k]-x[k]*y[i])**2 for i,k in combinations(range(4),2))
    for N in range(2,6):
        total=0
        for lab in product(range(N),repeat=4):
            X,Y=[ [sum(w for w,l in zip(seq,lab) if l==k)-sum(seq)/N for k in range(N)]
                   for seq in (x,y)]
            total+=sum((X[i]*Y[k]-X[k]*Y[i])**2 for i,k in combinations(range(N),2))
        assert total/N**4 == F((N-1)*(N-2),N**2)*j
        assert (total>0)==(N>=3)
        if N >= 3:
            # Sum the zero-mode square, fixing the flipped cycle to color 1.
            h = [1, 1, -2] + [0]*(N-3)
            energy = F(0)
            for i in range(4):
                for labels in product(h, repeat=3):
                    z = labels[:i] + (1,) + labels[i:]
                    d = sum(a*b for a, b in zip(x, z))
                    b = sum(a*b for a, b in zip(y, z))
                    energy += (d*y[i]-b*x[i])**2
            assert energy/N**3 == F(12, N)*j
    print('PASS  exterior product coefficient, two-color degeneracy and diagonal zero mode')


def compression():
    def compress(U, matrices):
        return np.einsum("xi,...xy,yj->...ij", U.conj(), matrices, U)

    rng=np.random.default_rng(1209)
    for N in (3,4,5,6):
        eye=np.eye(N,dtype=complex)
        basis=[]
        for i,j in combinations(range(N),2):
            p=np.outer(eye[i],eye[j])
            basis.extend([p+p.T,1j*(p-p.T)])
        basis.extend(np.diag(eye[i]-eye[-1]) for i in range(N-1))
        frames=[eye[:,[i,j]] for i,j in combinations(range(N),2)]
        root=np.exp(2j*np.pi/3)
        fourier=root**np.outer(np.arange(3),np.arange(3))/np.sqrt(3)
        frames.extend(np.einsum("ij,jk->ik", eye[:,tr], fourier[:,:2])
                      for tr in combinations(range(N), 3))
        for k in range(2*N+8):
            vals=rng.normal(size=N) if k>=N-1 else np.array([1]*(k+1)+[0]*(N-k-1))
            diag=np.diag(vals-vals.mean())
            # Include rotations of degenerate eigenspaces via additional random frames.
            extras=[np.linalg.qr(rng.normal(size=(N,2))+1j*rng.normal(size=(N,2)))[0]
                    for _ in range(N*N)]
            rows=[]
            for U in frames+extras:
                A=compress(U, diag)
                B=compress(U, np.array(basis))
                c=(np.einsum("ij,njk->nik", A, B)
                   - np.einsum("nij,jk->nik", B, A)).reshape(len(basis),4).T
                rows.extend([c.real,c.imag])
            assert np.linalg.matrix_rank(np.vstack(rows),tol=1.e-8)==N*N-2
        for e in product(range(4),repeat=3):
            A=compress(fourier, np.diag(e))
            v=abs((A[1,0]*A[2,1]*A[0,2]).imag)
            near(v,np.sqrt(3)*abs((e[0]-e[1])*(e[1]-e[2])*(e[2]-e[0]))/18)
    print('PASS  compression rank at sampled spectra and three-color imaginary product')


def haar_selection():
    # Exact roots-of-unity phase quadrature up to roundoff at fixed positive moduli.
    rng=np.random.default_rng(1119)
    for N in (3,4,5):
        mod=np.sqrt(rng.dirichlet(np.ones(N)))
        g=np.exp((2j*np.pi/3)*np.array(list(product(range(3),repeat=N))))*mod
        projs=g[:,:,None]*g[:,None,:].conj()
        one=projs.mean(axis=0)
        near(one,np.diag(mod**2))
        phase=g[:,0]*g[:,1].conj()
        X=(projs*phase.real[:,None,None]).mean(axis=0)
        Y=(projs*phase.imag[:,None,None]).mean(axis=0)
        Z=np.kron(X,Y)-np.kron(Y,X)
        near(Z.real,0)
        near(Z,Z.conj().T)
        assert set(zip(*np.where(abs(Z)>1e-12)))=={(1,N),(N,1)}
        # Integrate two identical projector factors over the Dirichlet moduli.
        idx=np.arange(N*N).reshape(N,N)
        P=np.eye(N*N)[idx.T.ravel()]
        J=(np.eye(N*N)+P)/(N*(N+1))
        for _ in range(5):
            A=rng.normal(size=(N,N))+1j*rng.normal(size=(N,N))
            A=A+A.conj().T
            result=N*(N+1)*np.einsum('ijkl,lj->ik',J.reshape((N,)*4),A)-np.trace(A)*np.eye(N)
            near(result,A)
    print('PASS  phase selection and symbol reconstruction at N=3,4,5')


def obstruction_zeros():
    # S3 path: group algebra coefficients for exp(log(2)*(P12+P23)).
    # Four eigenspaces of the 6-by-6 convolution operator give a rational matrix.
    n=3
    group=list(permutations(range(n)))
    C=np.zeros((6,6),dtype=object)
    I=np.eye(6,dtype=object)
    for i,p in enumerate(group):
        for t in (swap(3,0,1),swap(3,1,2)):
            C[group.index(compose(t,p)),i]+=1
    ex=np.zeros_like(C)
    ident=np.zeros_like(C)
    for l in (2,1,-1,-2):
        proj=I.copy()
        for j in (2,1,-1,-2):
            if l!=j:
                proj=(proj@(C-j*I))*F(1,l-j)
        assert np.array_equal(C@proj,l*proj)
        ident+=proj
        ex+=proj*(F(2)**l)
    assert np.array_equal(ident,I)
    # In u=1+y+1/y, traces of one, two and three cycles of colors
    # on a single permutation strand are u, u^2-2u, u^3-3u^2+3.
    t=[F(0)]*4
    for p,coef in zip(group,ex[:,0]):
        k=len(cycles(p))
        value={3:[0,0,0,1],2:[0,0,-2,1],1:[3,0,-3,1]}[k]
        t=[a+coef*b/4 for a,b in zip(t,value)]
    b,_,neg_a,_=t
    assert t==[F(7,16),0,-F(11,8),1]
    assert b*(4*(-neg_a)**3-27*b)<0
    # Single edge and field diag(1,-1,0,...,0)
    for N in range(4,41):
        k=N-2
        for eta in (F(1,8),F(1,2),F(9,10)):
            assert k*k-(1+eta)*(k*k+eta*(k-2)) == -eta*(k*k+(1+eta)*(k-2)) < 0
    print('PASS  exact three-site heat trace (N=3) and edge discriminants (N=4,...,40)')


def surface_measurement():
    # The four unbiased qutrit bases are a projective two-design.
    # Check against a general complex density, measuring only the two shell sites.
    rng=np.random.default_rng(4815)
    n=3
    om=np.exp(2j*np.pi/n)
    vectors=[*np.eye(n)]
    for x,y in product(range(n), repeat=2):
        vectors.append(np.array([om**(x*j*j+y*j) for j in range(n)])/np.sqrt(n))
    p=np.array([np.outer(v,v.conj()) for v in vectors])
    r=(n+1)*p-np.eye(n)
    near(np.mean(p,axis=0),np.eye(n)/n)
    X=rng.normal(size=(27,27))+1j*rng.normal(size=(27,27))
    # Explicit contractions avoid spurious floating-point flags in some BLAS kernels.
    state=np.einsum("ik,jk->ij", X, X.conj())
    assert np.isfinite(state).all() and np.trace(state).real > 0
    state/=np.trace(state)
    w=np.array([.2,.8])
    d=np.array([.05,-.05])
    loss=grad=mass=0.
    for i,j in product(range(12),repeat=2):
        basis=np.kron(np.kron(vectors[i],vectors[j])[:,None],np.eye(n))
        rem=np.einsum("xi,xy,yj->ij", basis.conj(), state, basis)/16
        weight=np.trace(rem).real
        assert np.isfinite(weight) and weight > 0
        exterior=rem/weight
        obs=w[0]*r[i]+w[1]*r[j]
        loss+=weight*(np.linalg.norm(obs-exterior)**2+1-np.trace(exterior@exterior).real)
        grad+=weight*np.linalg.norm(d[0]*r[i]+d[1]*r[j])**2
        mass+=weight
    near(mass,1.)
    def expectation_swap(i,j):
        perm=np.arange(27).reshape((3,3,3)).swapaxes(i,j).ravel()
        return np.trace(state[:,perm]).real
    K=np.array([[np.trace(r[0]@r[0]).real,expectation_swap(0,1)],
                [expectation_swap(0,1),np.trace(r[0]@r[0]).real]])
    near(loss,w@K@w+1-2*w@np.array([expectation_swap(0,2),expectation_swap(1,2)]))
    near(grad,d@K@d)
    # Path comparison for endpoint swaps, with spectral verification for three qutrit bonds.
    sites=4
    I=np.eye(n**sites)
    def cost(i,j):
        return I-I[np.arange(n**sites).reshape((n,)*sites).swapaxes(i,j).ravel()]
    diff=4*(sites-1)*sum(cost(i,i+1) for i in range(sites-1))-cost(0,sites-1)
    assert np.linalg.eigvalsh(diff)[0] >= -1.e-10
    print('PASS  measured qutrit surface identities and sample path inequality')


if __name__ == "__main__":
    check_source()
    check_signs()
    check_ewens()
    check_surgery()
    check_field_commutators()
    check_slow_rotations()
    check_color_and_fourier()
    check_exposure()
    check_replica()
    budget()
    shell_and_words()
    surface_measurement()
    haar_selection()
    angular()
    singular_weights()
    compression()
    wedge()
    weighted_trace()
    obstruction_zeros()
    check_obstruction()
    print("All finite checks passed. Analytic estimates and mass saturation are outside these tests.")
