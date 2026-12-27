"""Exhaust the original arithmetic model at small h. No random samples."""
from decimal import Decimal, localcontext
from fractions import Fraction as R
from functools import cache
from math import comb, prod
from collections import Counter
from check_full import prime, bit


@cache
def scaled(k, count, s2):
    # For s=s2/2 this returns 2**(q+k*count) times H_q(count;s).
    # All entries share a fixed product denominator at one depth.
    if k == 0:
        return s2 if not count else 2
    return sum(comb(count,i)*scaled(k-1,i,s2)*scaled(k-1,count-i,s2)
               for i in range(count+1))


def fmt(x):
    return f"{float(x):.10f}"


def census(h, raw=None):
    n = 2**h
    Y = h**3
    with localcontext() as ctx:
        ctx.prec = 48
        T = int(n*Decimal(n).ln())
    pool = [p for p in range(Y+1, 2*Y+1) if prime(p)]
    P = len(pool)
    cols = []
    ell = 17
    while len(cols) < T:
        if not Y < ell <= 2*Y and prime(ell):
            cols.append(ell)
        ell += 32
    # Bit j is set on a negative symbol at column j.
    masks = [sum(bit(c,p) << j for j,c in enumerate(cols)) for p in pool]
    hist = Counter()
    seen = [0]*(h+1)
    sums = [[0,0] for k in range(h+1)]

    def visit(d, start, cells):
        k = h-d
        seen[k] += 1
        sizes = [c.bit_count() for c in cells]
        for s2 in (0,1):
            sums[k][s2] += prod(scaled(k,t,s2) for t in sizes)
        if k == 1:
            for i in range(start,P):
                mask = masks[i]
                holes = sum((a == 0) + (a == c) for c in cells for a in (c & mask,))
                hist[holes] += 1
            return
        for i in range(start,P):
            mask = masks[i]
            children = []
            for c in cells:
                a = c & mask
                children.extend((a, c ^ a))
            visit(d+1, i+1, children)

    if raw is None:
        visit(0,0,[(1 << T)-1])
    else:
        lines = raw.splitlines()
        assert lines[0] == f"panel {h} {P} {T} {cols[-1]}"
        for line in lines[1:]:
            tag, *entries = line.split()
            nums = list(map(int,entries))
            if tag == 'holes':
                u, freq = nums
                assert not hist[u] and 0 <= u < n and freq > 0
                hist[u] = freq
            else:
                assert tag == 'level'
                k, num, s0, s1 = nums
                assert not seen[k] and 0 <= s0 <= s1
                seen[k] = num
                sums[k] = [s0,s1]
    seen[0] = sum(hist.values())
    sums[0][0] = hist[0]*(1 << n)
    sums[0][1] = sum(v*(1 << (n-u)) for u,v in hist.items())
    assert seen == [comb(P,h-k) for k in range(h+1)]
    print(f"h={h}  Y={Y}  P={P}  n={n}  T={T}  last_column={cols[-1]}  panels={seen[0]}")
    print("Histogram of holes", sorted(hist.items()))
    print("Mean holes",fmt(R(sum(u*v for u,v in hist.items()),seen[0])),
          "  iid",fmt(n*R(n-1,n)**T))
    for s2 in (0,1):
        s = R(s2,2)
        F = [R(sums[k][s2], seen[k] << (n+k*T)) for k in range(h+1)]
        assert F[h] == sum(comb(n,v)*(s-1)**v*R(n-v,n)**T for v in range(n+1))
        assert F[0] == sum(s**u*v for u,v in hist.items()) / seen[0]
        effects = [F[k-1]-F[k] for k in range(1,h+1)]
        assert sum(effects) == F[0]-F[h]
        print(f"s={s}  arithmetic={fmt(F[0])}  iid={fmt(F[h])}  difference={fmt(F[0]-F[h])}")
        print("  E F_k from k=0 to h", " ".join(map(fmt,F)))
        print("  Signed differences from k=1 to h", " ".join(map(fmt,effects)))
    print("PASS  All subset totals, exact iid endpoints, and signed sums")
    print()


if __name__ == "__main__":
    import sys
    from pathlib import Path
    from contextlib import redirect_stdout
    from io import StringIO
    if len(sys.argv) == 1:
        for h in (4,5,6):
            census(h)
    elif len(sys.argv) == 2:
        for h in (4,5,6,7):
            result = census(h,(Path(sys.argv[1])/f'h{h}.raw').read_text())
            if h <= 6:
                with redirect_stdout(StringIO()):
                    assert result == census(h)
                print("Independent Python counts and both integer totals agree at every depth for h =",h)
                print()
    else:
        raise SystemExit("Pass a directory containing h4.raw through h7.raw or no arguments.")
