"""Finite algebra tests for the proposed prime-table comparison. No asymptotic oracle."""
from fractions import Fraction as R
from functools import cache
from itertools import combinations, permutations, product
from math import comb, isqrt, prod

if not __debug__:
    raise RuntimeError("Run without -O so that all exact checks execute.")


def prime(x):
    return x >= 2 and all(x % d for d in range(2, isqrt(x)+1))


def bit(ell, p):
    value = pow(ell, (p-1)//2, p)
    assert value in (1, p-1)
    return int(value != 1)


def chi(a, b):
    return (-1)**((a & b).bit_count())


def counts(words, d):
    result = [0]*(1 << d)
    for w in words:
        result[w & ((1 << d)-1)] += 1
    return result


def fourier(values):
    return [sum(chi(k, y)*v for y, v in enumerate(values))*R(1, len(values))
            for k in range(len(values))]


def inverse(coefs):
    return [sum(chi(k, y)*v for k, v in enumerate(coefs))
            for y in range(len(coefs))]


def conv(kernel, field):
    return [sum(w*field[z ^ y] for y, w in enumerate(kernel) if w)
            for z in range(len(field))]


def interpolate(words, h):
    n = 2**h
    F = [R(n*v, len(words)) for v in counts(words, h)]
    a = fourier(F)
    assert a == [R(sum(chi(k, w) for w in words), len(words)) for k in range(n)]
    assert inverse(a) == F
    nodes = (R(3, 4), R(0), R(-3, 4))
    weights = [prod((1-u)/(t-u) for u in nodes if u != t) for t in nodes]
    for j in range(3):
        assert sum(w*t**j for t,w in zip(nodes, weights)) == 1
    assert sum(map(abs, weights)) == 2/nodes[0]**2-1
    kernels = [[prod(1+t*chi(1 << i, y) for i in range(h))/n
                for y in range(n)] for t in nodes]
    for t, kernel in zip(nodes, kernels):
        assert min(kernel) >= 0 and sum(kernel) == 1
        assert conv(kernel, F) == inverse([v*t**k.bit_count() for k,v in enumerate(a)])
    residual = [int(y == 0)-sum(w*kernel[y] for w,kernel in zip(weights,kernels))
                for y in range(n)]
    for support in ([0], list(range(8)), [w for w in range(n) if w.bit_count() <= 2]):
        pi = [R(int(w in support), len(support)) for w in range(n)]
        K = conv(pi, residual)
        assert all(v == 0 for k,v in enumerate(fourier(K)) if k.bit_count() <= 2)
        assert conv(K, F) == conv(pi, conv(residual, F))
        low = inverse([v if k.bit_count() <= 2 else 0 for k,v in enumerate(a)])
        assert conv(K, low) == [0]*n
    print("PASS  Walsh coefficients, smoothing at 3 nodes, interpolation and 3 kernels at all", n, "centers")


def slot_test(pool, cols):
    h = 3
    total = 0
    nonzero = 0
    for v in (2, 3, 4):
        # The offsets can prescribe different labels for the distinct hit positions.
        aligned = [sum(bit(c,p) << i for i,p in enumerate(pool[:h])) for c in cols[:v]]
        for offsets in ([0]*v, list(range(v)), [1,3,1,6][:v], aligned):
            for rows in permutations(pool[:6], h):
                A = []
                for i,p in enumerate(rows):
                    signs = [bit(cols[j], p) ^ ((offsets[j] >> i) & 1) for j in range(v)]
                    A.append(2**(v-1)*int(len(set(signs)) == 1))
                word = [sum(bit(c, p) << i for i,p in enumerate(rows)) for c in cols[:v]]
                direct = sum(all((w ^ e) == z for w,e in zip(word,offsets)) for z in range(2**h))
                assert prod(A) == direct*2**(h*(v-1))
                nonzero += bool(direct)
                partial = 0
                for size in range(h+1):
                    for U in combinations(range(h), size):
                        expansion = sum((-1)**(size-i)*prod(A[t] for t in I)
                                        for i in range(size+1) for I in combinations(U, i))
                        assert expansion == prod(A[t]-1 for t in U)
                        partial += expansion
                assert partial == prod(A)
                total += 1
    assert nonzero
    print("PASS  Translated joint-hit counts and signed slot expansion on", total, "ordered cases")


def stopping_test():
    # Test the deterministic charging argument with overlapping witnesses.
    # An additional forbidden set stands for a possible earlier long failure.
    short = (0b0001111, 0b1111000)
    bad = short + (0b0110110,)
    def regular(mask):
        return all(mask & w != w for w in bad)
    count = 0
    for mask in range(128):
        items = [i for i in range(7) if mask >> i & 1]
        g = [0]*9
        fail = [0]*8
        for size in range(len(items)+1):
            for seq in permutations(items, size):
                m = sum(1 << i for i in seq)
                if regular(m):
                    g[size] += 1
                    fail[size] += sum(not regular(m | (1 << i)) for i in items if i not in seq)
        for v in range(len(items)+1):
            assert (len(items)-v)*g[v] == g[v+1] + fail[v]
            if any(mask & w == w for w in short):
                assert g[v] <= sum(fail[v:v+4])
                count += 1
    print("PASS  First-failure recursion on 128 hit sets and", count, "short-witness inequalities")


def matrix_test(words):
    h = 4
    n = 2**h
    masks = [k for k in range(n) if k.bit_count() <= 1]
    high = [k for k in range(n) if abs(h-2*k.bit_count()) >= 2]
    P = [[R(sum(chi(k, x ^ y) for k in masks), n) for y in range(n)] for x in range(n)]
    assert all(sum(x*x for x in row) == R(len(masks),n) for row in P)
    def project(f):
        return [sum(w*v for w,v in zip(row, f)) for row in P]
    means = [R(5 if y & 1 else 3) for y in range(n)]
    assert project(means) == means
    base = counts(words[:128], h)
    def trace_sq(f):
        low = project(f)
        mu = R(sum(f), n)
        W = [((a-b)**2-a)/mu for a,b in zip(f, low)]
        A = [[sum(chi(i ^ j, y)*w for y,w in enumerate(W))/n
              for i in high] for j in high]
        return sum(x*x for row in A for x in row)
    value = trace_sq(base)
    assert value > 0
    assert all(trace_sq([base[y ^ z] for y in range(n)]) == value for z in range(n))
    # Exact Poisson factorial moments E(X)_1 and E(X)_2 suffice for the replacement.
    for rate in set(means):
        assert rate**2 + rate - 2*rate*rate + rate**2 - rate == 0
    print("PASS  Block projection, unequal type means and compressed trace under all 16 translations")


@cache
def H(q, S, s):
    if q == 1:
        return s if S == 0 else R(1)
    return sum(comb(S,i)*H(q//2,i,s)*H(q//2,S-i,s) for i in range(S+1)) / 2**S


def allocations(words, h):
    n = 2**h
    runs = 0
    for s in (R(1,3), R(3,4)):
        for T in (0, 17, 127, 263):
            data = words[:T]
            levels = [counts(data,h-k) for k in range(h+1)]
            F = [prod(H(2**k,c,s) for c in cs) for k,cs in enumerate(levels)]
            assert F[0] == s**levels[0].count(0)
            assert F[-1] == sum(comb(n,i)*(s-1)**i*R(n-i,n)**T for i in range(n+1))
            partial = 0
            for k in range(1,h+1):
                q = 2**k
                child = levels[k-1]
                width = len(levels[k])
                actual = prod(H(q//2,child[y],s)*H(q//2,child[y+width],s) for y in range(width))
                assert actual == F[k-1]
                partial += actual - F[k]
                assert partial == F[0] - F[k]
                runs += 1
    print("PASS  Fair allocation against inclusion-exclusion and", runs, "telescoping prefix identities")


def directional(words,h):
    seen = 0
    for j in range(1,h):
        Q = 2**j
        d = h-j
        n = 2**h
        S = counts(words, d)
        a = 1 - R(1,2*Q)
        for i in range(d):
            flip = 1 << i
            merged = [0]*(2**(d-1))
            for w in words:
                w &= (1 << d)-1
                deleted = (w & (flip-1)) | ((w >> (i+1)) << i)
                merged[deleted] += 1
            lhs = 2*Q*sum(a**v for v in merged)
            rhs = n*sum(a**(v+S[y ^ flip]) for y,v in enumerate(S))/len(S)
            assert lhs == rhs
            seen += 1
    print("PASS  Single-flip inner product against", seen, "direct coordinate deletions")
    for q in (4,8,16):
        for S in range(19):
            w = q*(1-R(1,q))**S
            a = 1-R(2,q)
            z = R(1,(q-1)**2)
            X = [(q//2)*(a**i+a**(S-i)) for i in range(S+1)]
            mean = sum(comb(S,i)*v for i,v in enumerate(X))/2**S
            variance = sum(comb(S,i)*(v-mean)**2 for i,v in enumerate(X))/2**S
            assert mean == w
            assert variance == w*w*(((1+z)**S+(1-z)**S)/2-1)
    print("PASS  Fair split mean and variance in 57 cases")


def bilinear():
    # Integrate the mixed derivatives using the finite Walsh expansion.
    h = 6
    s = R(3,5)
    groups = ((0,1,2), (3,4), (5,))
    def test(signs):
        return s**sum(len({(signs >> j) & 1 for j in group}) == 1 for group in groups)
    f = [test(x) for x in range(2**h)]
    a = fourier(f)
    assert all(v == 0 for k,v in enumerate(a) if k.bit_count() % 2)
    for x in range(2**h):
        val = 0
        for i,j in permutations(range(h), 2):
            pair = (1 << i) | (1 << j)
            for k,c in enumerate(a):
                if k & pair == pair:
                    m = k.bit_count()
                    # Integral of (1-r) r**(m-2), multiplied by the two actual signs.
                    val += chi(pair,x)*chi(k ^ pair,x)*c*R(1,m*(m-1))
        assert val == f[x]-a[0]
    print("PASS  Bilinear Taylor identity for the final split on all 64 sign assignments")


def centered_moments():
    # Compute E(Poisson(rate)-rate)^j independently from raw factorial
    # moments and from partitions into non-singleton blocks.
    count = 0
    for rate in (R(0), R(1,3), R(3), R(27,4), R(80)):
        raw, centered, stirling = [R(1)], [R(1)], [1]
        for j in range(1, 21):
            stirling = [0]+[(stirling[k]*k if k < j else 0)+stirling[k-1] for k in range(1,j+1)]
            raw.append(sum(c*rate**k for k,c in enumerate(stirling)))
            lhs = sum(comb(j,k)*(-rate)**(j-k)*raw[k] for k in range(j+1))
            rhs = rate*sum(comb(j-1,k-1)*centered[j-k] for k in range(2,j+1))
            assert lhs == rhs
            centered.append(rhs)
            count += 1
    print("PASS  Central Poisson moment polynomials from two recursions in", count, "cases")


def geometry(words, h):
    # Compare every fixed-radius convolution eigenvalue with the
    # hypergeometric product formula. Test quadratic forms separately.
    n = 1 << h
    sets = []
    data = counts(words[:119], h)
    sets.append([int(a == 0) for a in data])
    sets.append([int(a <= 1) for a in data])
    sets.append([int(a == 0 and x % 2 == 0) for x,a in enumerate(data)])
    coeffs = [fourier(f) for f in sets]
    checked = 0
    for r in range(h+1):
        sphere = [z for z in range(n) if z.bit_count() == r]
        eigen = []
        for mask in range(n):
            i = mask.bit_count()
            direct = R(sum(chi(mask,z) for z in sphere), len(sphere))
            exact = R(sum((-1)**s*comb(i,s)*comb(h-i,r-s) for s in range(r+1)), comb(h,r))
            assert direct == exact
            assert direct == R((-1)**i * sum(chi(mask,z ^ (n-1)) for z in sphere), len(sphere))
            eigen.append(direct)
            checked += 1
        for f, coefs in zip(sets,coeffs):
            pairs = sum(f[x]*f[x ^ z] for x in range(n) for z in sphere)
            assert R(pairs, n*len(sphere)) == sum(v*a*a for v,a in zip(eigen,coefs))
    for mask in range(n):
        block_sizes = [2, 2, h-4]
        block_counts = [(mask & 3).bit_count(), ((mask >> 2) & 3).bit_count(), (mask >> 4).bit_count()]
        assert abs(1-R(2*mask.bit_count(),h)) <= max(abs(1-R(2*i,b)) for i,b in zip(block_counts,block_sizes))
    print("PASS  All", checked, "sphere multipliers, 21 pair identities and full-to-block degree bound")


def clipped_load(words,h):
    # This tests the exact partition of the load at a finite threshold.
    # It does not replace the ordinary part by its asymptotic mean.
    n = 1 << h
    tests = 0
    for depth in (1,2,3,4):
        q = 2**depth
        for T in (47,173,307):
            cells = counts(words[:T],h-depth)
            prob = 1-R(1,q)
            load = q*sum(prob**x for x in cells)
            for threshold in (1,3,8,15):
                excess = R(n, len(cells))*sum(prob**x for x in cells if x < threshold)
                normal = R(n, len(cells))*sum(prob**x for x in cells if x >= threshold)
                assert load == excess + normal
                tests += 1
    print("PASS  Exact division of fair continuation load in", tests, "cases")


def main():
    h = 6
    Y = h**3
    pool = [p for p in range(Y+1, 2*Y+1) if prime(p)]
    cols = []
    ell = 17
    while len(cols) < 320:
        if not Y < ell <= 2*Y and prime(ell):
            cols.append(ell)
        ell += 32
    rows = pool[:h]
    words = [sum(bit(c,p) << i for i,p in enumerate(rows)) for c in cols]
    print("Finite prime panel with Y =", Y, "and rows", rows)
    print("Increasing columns =", len(cols), "first =", cols[0], "last =", cols[-1])
    interpolate(words,h)
    slot_test(pool, cols)
    stopping_test()
    matrix_test(words)
    allocations(words, h)
    directional(words, h)
    bilinear()
    centered_moments()
    clipped_load(words,h)
    geometry(words,h)
    print("All finite checks passed. The asymptotic estimates and B14 cancellation are outside this test.")


if __name__ == "__main__":
    main()
