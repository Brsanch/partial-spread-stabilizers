"""Finite construction checks for partial spreads and stabilizers. Run with Python 3.10+."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path

# 0, 1, w, w+1 with w^2=w+1. Absolute trace is the high bit.
M = ((0, 0, 0, 0), (0, 1, 2, 3), (0, 2, 3, 1), (0, 3, 1, 2))


def check65():
    path = Path(__file__).with_name('ququart65.csv')
    header = ['site'] + [f'{a}{i}' for a in 'xz' for i in range(5)]
    sites = []
    for j, (u, v, w) in enumerate(product(range(4), repeat=3)):
        c = 3 if u < 2 and v < 2 and w == 0 else 1
        sites.append([j, 1, 0, u, v, w] + [M[c][z] for z in (0, 1, w, u ^ w, v)])
    sites.append([64, 0, 0, 1, 0, 0, 0, 0, 0, 0, 2])
    generated = ''.join(','.join(map(str, row))+'\n' for row in [header, *sites])
    assert generated.encode('ascii') == path.read_bytes()
    # Enumerate the actual Pauli strings. Four bits per site, no elimination.
    gens = [[M[c][site[i+1]] | (M[c][site[i+6]] << 2) for site in sites]
            for c in (1, 2) for i in range(5)]

    def syndrome(j, e):
        return sum(((M[e & 3][r[j] >> 2] ^ M[e >> 2][r[j] & 3]) >> 1) << i
                   for i, r in enumerate(gens))

    span = {bytes(65)}
    for row in gens:
        acc = 0
        for j, e in enumerate(row):
            acc ^= syndrome(j, e)
        assert acc == 0
        span |= {bytes(x ^ y for x, y in zip(row, r)) for r in span}
    weights = Counter(65 - r.count(0) for r in span)
    assert len(span) == 1024 and weights == {0: 1, 60: 48, 61: 960, 64: 15}
    single = {syndrome(j, e): j for j in range(65) for e in range(1, 16)}
    assert len(single) == 975 and 0 not in single
    hits = sum(single.get(x ^ y, i) not in (i, j)
               for (x, i), (y, j) in combinations(single.items(), 2))
    assert hits == 3*148320
    print('65 site stabilizer weights', dict(sorted(weights.items())),
          'single syndromes', len(single), 'logical triples', hits // 3)


def check66():
    # The separate GF(4) CSS construction. Binary entries suffice.
    ones = (1 << 66) - 1
    xs, zs = [ones, 3, 12, 48], [ones]
    assert rank(xs)+rank(zs) == 5
    assert all((x & z).bit_count() % 2 == 0 for x in xs for z in zs)
    assert xs[0] == zs[0] == ones
    # Every site sees all GF(4) multiples of both rows. Trace(1)=0.
    for x, z in product(range(4), repeat=2):
        if x or z:
            assert any(M[c][x] >> 1 or M[c][z] >> 1 for c in (1, 2))
    logical = 3 << 6
    assert logical.bit_count() == 2 and rank(zs+[logical]) > rank(zs)
    assert all((x & logical).bit_count() % 2 == 0 for x in xs)
    print('66 site CSS rank 5, distance 2')


def endpoints():
    """Recompute the five-row change in every field 2 < q <= 16."""
    for q in (3, 4, 5, 7, 8, 9, 11, 13, 16):
        def add(x, y):
            if q == 9:
                return (x+y) % 3 + 3*((x//3+y//3) % 3)
            return x ^ y if q % 2 == 0 else (x+y) % q

        def mul(x, y):
            if q == 9:  # i^2=-1
                return (x*y-x//3*(y//3)) % 3 + 3*((x*(y//3)+y*(x//3)) % 3)
            if q % 2:
                return x*y % q
            z = 0
            while y:
                if y & 1:
                    z ^= x
                y >>= 1
                x <<= 1
                if x >= q:
                    x ^= {4: 7, 8: 11, 16: 19}[q]
            return z

        F = range(q)
        assert all({mul(x, y) for y in F} == set(F) for x in F if x)
        neg = next(x for x in F if add(1, x) == 0)
        # b^3=h+k*b+l*b^2. No root in F means no invariant line.
        h, k, l = next((h, k, l) for h, k, l in product(F, repeat=3)
                       if all(mul(mul(x, x), x) != add(h, mul(x, add(k, mul(l, x))))
                              for x in F))
        acc = dict.fromkeys(combinations(range(5), 2), 0)
        for x, y, z in product(F, repeat=3):
            a = (1, 0, x, y, z)
            b = (0, 1, mul(z, h), add(x, mul(z, k)), add(y, mul(z, l)))
            c = 1
            if q % 2 and y == z == 0:
                c = {0: neg, 1: 2, neg: 2}.get(x, 1)
            elif q % 2 == 0 and x < 2 and y < 2 and z == 0:
                c = add(1, 2)
            assert c
            for i, j in acc:
                det = add(mul(a[i], b[j]), mul(neg, mul(a[j], b[i])))
                acc[i, j] = add(acc[i, j], mul(c, det))
        assert {ij: v for ij, v in acc.items() if v} == {(2, 3 if q % 2 else 4): 2}
    print('r=5 vertical residual verified at q=3,4,5,7,8,9,11,13,16')


def rank(columns):
    pivots = {}
    for v in columns:
        while v:
            i = v.bit_length()
            if i not in pivots:
                pivots[i] = v
                break
            v ^= pivots[i]
    return len(pivots)


def wedge(u, v, d):
    # Flatten u v^T + v u^T over F2.
    return sum((((u >> i & 1) * v) ^ ((v >> i & 1) * u)) << (i*d) for i in range(d))


def masks5():
    """Nonzero pairs of binary quadratics on a 5-flat, with a constant plane."""
    tables = {}
    for a in range(32):
        x, y, z, u, v = (a >> i & 1 for i in range(5))
        pairs = [(1 ^ x, h ^ c) for h in (0, y*z, y*z ^ u*v, y) for c in (0, 1)]
        pairs += [((1 ^ x)*(1 ^ y), x*z ^ y*u ^ z*u), (1 ^ (1 ^ x)*(1 ^ y), 1 ^ z*u)]
        for j, (f, g) in enumerate(pairs):
            tables.setdefault(j, []).append(f + 2*g)
    masks = {}
    for vals in tables.values():
        # Relabel so 0,1,2,3 is a constant nonzero affine plane.
        for i, j in combinations(range(5), 2):
            step = [i, j] + [k for k in range(5) if k not in (i, j)]
            for a in range(32):
                plane = {vals[a ^ (b << i) ^ (c << j)] for b, c in product(range(2), repeat=2)}
                if len(plane) == 1 and 0 not in plane:
                    tab = [vals[a ^ sum(((h >> k) & 1) << e for k, e in enumerate(step))]
                           for h in range(32)]
                    masks[32-tab.count(0)] = [M[v][M[tab[0]][tab[0]]] for v in tab]
                    break
            else:
                continue
            break
    assert sorted(masks) == list(range(16, 33, 2))
    return masks


def binary():
    # Exercise the binary t=4 construction, independently of GF(4) graph lifting.
    masks = masks5()
    # Horizontal vectors 1+b^2,b. Vertical partners b^2,b^3 within U.
    a, b, c, e = 5, 2, 4, 8
    forms = {1: [(a, c), (b, e)], 2: [(a, e), (b, c ^ e)],
             3: [(a, c ^ e), (b, c)], 4: [(a, c), (b, e), (a, b)]}
    for pairs in forms.values():
        tensor = 0
        for x, y in pairs:
            tensor ^= wedge(x, y, 4)
        assert rank((tensor >> (4*i)) & 15 for i in range(4)) == 4
    count = 0
    for d, modulus in [(5, 0b100101), (6, 0b1000011), (7, 0b10000011), (8, 0x11b)]:
        size = 1 << d

        def times_b(x):
            return (x << 1) ^ (modulus if x >= size//2 else 0)

        basis = [1 << i for i in range(d)]
        assert rank(wedge(x, times_b(y), d) ^ wedge(y, times_b(x), d)
                    for x, y in combinations(basis, 2)) == d*(d-1)//2
        blocks, tensors, singles = [], [], set()
        for slope in range(size):
            cols, images = [], [0]
            for k in range(4):
                v = (1 << k) | (slope << 4)
                cols.append(v)
                images += [x ^ v for x in images]
                slope = times_b(slope)
            singles.update(images[1:])
            blocks.append(cols)
            data = {0: 0}
            for key, pairs in forms.items():
                data[key] = 0
                for u, v in pairs:
                    data[key] ^= wedge(images[u], images[v], d+4)
            tensors.append(data)
        assert len(singles) == 15*size and 0 not in singles
        for n in range(size//2+1, size+2):
            left, colors = n - n % 2, []
            while left:
                width = min(32, left if left <= 32 else left-16)
                colors.extend(masks[width])
                left -= width
            assert len(colors) <= size and colors[:4] == [1]*4
            total = 0
            columns = []
            if n % 2:
                colors[:4] = [4]*4
                columns.extend([16, 32, 64, 128])
                total = wedge(16, 64, d+4) ^ wedge(32, 128, d+4)
            for i, color in enumerate(colors):
                if color:
                    total ^= tensors[i][color]
                    columns.extend(blocks[i])
            assert len(columns) == 4*n and total == 0 and rank(columns) == d+4
            count += 1
    assert count == sum(2**(d-1)+1 for d in range(5, 9))
    print('binary t=4 direct isotropy and rank checks', count, 'length/redundancy pairs')


def small_qmds():
    # Weights on (1,x,y,Norm) in lex order, then infinity.
    words = {3: ['0000001111', '0000121021', '0001112220', '0001111112',
                 '0011212111', '0111221221', '1111112221'],
             4: ['00000000000001232', '00000000001100111', '00000000001101323',
                 '00000000001113312', '00000000012311112', '00000000112211223',
                 '00000001111311121', '00000011111112123', '00000111111311212',
                 '00001111112211223', '00011111111211131', '00111111111112122',
                 '01111111111213112', '11111111112211223']}
    for q, masks in words.items():
        pts = [(1, x, y, (x*x+y*y) % 3 if q == 3 else
                M[x][x] ^ M[x][y] ^ M[2][M[y][y]]) for x, y in product(range(q), repeat=2)]
        pts.append((0, 0, 0, 1))
        assert all(p[-1] for p in pts[1:]) and len(masks) == q*q-2
        for n, mask in enumerate(masks, 4):
            assert len(mask) == len(pts) and len(mask)-mask.count('0') == n
            for row in zip(*pts):
                s = 0
                for w, x in zip(map(int, mask), row):
                    s = (s+w*x) % q if q == 3 else s ^ M[x][w]
                assert s == 0
    print('r=4 moment witnesses at q=3,4 verified')


def thinning():
    def moments(q, pts, weights):
        for i in range(len(pts[0])):
            for j in range(i+1):
                val = 0
                for p, w in zip(pts, weights, strict=True):
                    val = (val ^ M[w][M[p[i]][p[j]]] if q == 4 else
                           (val+w*p[i]*p[j]) % q)
                assert val == 0
        return len(weights)-weights.count(0)

    pts = [(1, *p) for p in product(range(3), repeat=3)]
    for n in range(9, 28):
        g = [((n > 18)-(n < 18))*int(i < abs(n-18)) for i in range(9)]
        vals = [((z + (0, x*x+y*y, x*y)[n % 3])**2+g[3*x+y]) % 3
                for _, x, y, z in pts]
        assert moments(3, pts, vals) == n
    pts = [(1, *p) for p in product(range(4), repeat=2)]
    vals = [[int(x < k) for _, x, y in pts] for k in range(1, 5)]
    for c in (0, 1):
        vals.append([M[x][y] ^ c for _, x, y in pts])
        vals.append([M[x][x] ^ M[x][y] ^ M[2][M[y][y]] ^ c for _, x, y in pts])
    sizes = {moments(4, pts, v) for v in vals}
    assert set(range(17, 33)) <= {a+b for a in sizes for b in sizes}
    for q in (5, 7, 11):
        for n in range(4, q+1):
            weights = []
            for x in range(n):
                den = 1
                for y in range(n):
                    if x != y:
                        den = den*(x-y) % q
                weights.append(pow(den, -1, q))
            assert moments(q, [(1, x) for x in range(n)], weights) == n
    print('scalar masks and quadratic moments verified')


def bounds():
    from math import comb
    a = Fraction(3**8, 2**15) + Fraction(3**11, 2**24)
    b = (Fraction(63, 7**4) + Fraction(2**12*comb(20, 4), 7**5*comb(15, 4))
         + Fraction(2**36, 7**17))
    c = (Fraction(2**45, 7**17) + Fraction(2**29, 7**12) + Fraction(2**36, 7**16)
         + 945*(Fraction(1, 7**4) + Fraction(3, 7**10) + Fraction(128, 7**12)))
    for bound, ceiling in zip((a, b, c), (211, 893, 587), strict=True):
        assert bound < Fraction(ceiling, 1000)
        print("Relative error bound:", bound)
    # The upper bound 132 is an external geometric input, not a search result.
    reached = {r: 1 + (2**r-2**(4+r%4))//15 for r in range(8, 13)}
    assert list(reached.values()) == [17, 33, 65, 129, 273]
    upper = dict(reached)
    upper[11] = 132
    assert [(upper.get(r-1, 3)+1, reached[r]) for r in reached] == [
        (4, 17), (18, 33), (34, 65), (66, 129), (133, 273)]
    print("Ququart lower constructions by binary redundancy:", reached)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled')
    check65()
    check66()
    endpoints()
    small_qmds()
    thinning()
    binary()
    bounds()
