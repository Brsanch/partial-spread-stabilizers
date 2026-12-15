"""Independent finite section proof for the ternary boundary. Python 3.10+."""
from collections import Counter
from itertools import combinations, product

F = range(27)
ALL = (1 << 27) - 1
EX = (tuple(range(12)), (0,1,2,4,7,8,9,11,13,14,17,18),
      (0,1,2,5,6,8,9,11,12,13,18,21))
TIGHT = (0,1,3,4,5,6,7,8,10,11,13,18)


def digits(x):
    return x % 3, x // 3 % 3, x // 9


def field(a, b, c):
    return a % 3 + 3*(b % 3) + 9*(c % 3)


def multiply(x, y):
    a, b, c = digits(x)
    u, v, w = digits(y)
    r = b*w + c*v
    return field(a*u+r, a*v+b*u+r+c*w, a*w+b*v+c*u+c*w)


def actions():
    for a in range(1, 27):
        row = [multiply(x, a) for x in F]
        for _ in range(3):
            for i, j, k in map(digits, F):
                yield tuple(1 << field(x+i, y+j, z+k) for x, y, z in map(digits, row))
            row = [multiply(x, multiply(x, x)) for x in row]


def column(x):
    a, b, c = digits(x)
    # (1,x,x wedge bx) in the basis 1,b,b^2 for b^3=b+1
    return 1, a, b, c, (a*(a+c)-b*c)%3, (a*b-c*c)%3, (b*b-c*(a+c))%3


COLS = tuple(map(column, F))
GROUP = tuple(actions())


def mask(labels):
    return sum(1 << i for i in labels)


def bits(m):
    while m:
        yield m & -m
        m &= m - 1


def move(m, g):
    return sum(g[b.bit_length()-1] for b in bits(m))


def dot(a, b):
    return sum(x*y for x, y in zip(a, b)) % 3


def projective():
    for u in product(range(3), repeat=7):
        if next((x for x in u if x), 0) == 1:
            w = [dot(u, h) for h in COLS]
            yield (mask(i for i in F if not w[i]), mask(i for i in F if w[i] == 2), u)


ROWS = tuple(projective())
BLOCKS = {z for z, _, _ in ROWS if z.bit_count() >= 9}


def sections():
    todo = set(BLOCKS)
    while todo:
        h = min(todo, key=lambda z: (-z.bit_count(), z))
        orbit = {move(h, g) for g in GROUP}
        assert orbit <= todo
        todo -= orbit
        stab = [g for g in GROUP if move(h, g) == h]
        for k in range(h.bit_count(), 8, -1):
            seen = set()
            for missing in combinations(bits(h), h.bit_count()-k):
                a = h ^ sum(missing)
                if a not in seen:
                    family = {move(a, g) for g in stab}
                    seen.update(family)
                    yield h, a, len(orbit)*len(family)


def gradient(r):
    # b_r as a covector
    assert r.bit_count() == 13
    a = [0]*7
    for z, n, u in ROWS:
        if not r & z:
            t = sign(r, n)
            for i in range(7):
                a[i] += t*u[i]
    return tuple(x % 3 for x in a)


def rank(rows):
    echelon = {}
    for row in rows:
        v = list(row)
        for i, pivot in echelon.items():
            v = [(a-v[i]*b) % 3 for a, b in zip(v, pivot)]
        if any(v):
            i = next(j for j, x in enumerate(v) if x)
            echelon[i] = [x*v[i] % 3 for x in v]
    return len(echelon)


def numerator(t, y):
    m = t.bit_count()
    return (1 << m) + sum((3*(not dot(u, y))-1)*(-1)**(m-(t & z).bit_count())
                           * (1 << (t & z).bit_count()) for z, n, u in ROWS)


def sign(r, n):
    return 1-2*((n & r).bit_count() % 2)


def top(t):
    assert t.bit_count() == 14
    return sum(sign(t, n) for z, n, _ in ROWS if not z & t) % 3


def polar(forms, x, y):
    return sum(s*sign(n, x | y) for z, n, s in forms if not z & (x | y)) % 3


def kernel(v):
    return mask(i for i in F if not dot(v, COLS[i]))


def extensions(h, a):
    # Count flags for a single representative section h and its occupied part a.
    k = a.bit_count()
    starts = triangles = count = 0
    for prefix in combinations(bits(ALL ^ h), 12-k):
        r = a | sum(prefix)
        tail = ALL ^ h
        if prefix:
            tail &= -(2*prefix[-1])  # remaining points must be larger
        if tail.bit_count() < 3:
            continue
        starts += 1
        bad2, bad3 = [], []
        for z in BLOCKS:
            left = k-(z & r).bit_count()
            if left < 0:
                tail = 0
                break
            if left == 0:
                tail &= ~z
                if tail.bit_count() < 3:
                    break
            if left == 1:
                bad2.append(z)
            if left == 2:
                bad3.append(z)
        if tail.bit_count() < 3:
            continue

        forms = [(z, n, sign(r, n)) for z, n, u in ROWS if not r & z]
        nb = {}
        for x in bits(tail):
            above = tail & -(2*x)
            for z in bad2:
                if z & x:
                    above &= ~z
            nb[x] = sum(y for y in bits(above) if not polar(forms, x, y))
        for x in nb:
            for y in bits(nb[x]):
                third = nb[x] & nb[y]
                if not third:
                    continue
                for z in bad3:
                    if z & x and z & y:
                        third &= ~z
                triangles += third.bit_count()
                # Omission of i supplies a linear equation on the final point.
                for i in bits(r):
                    if not third:
                        break
                    third &= kernel(gradient((r ^ i) | x | y))
                count += third.bit_count()
    return starts, triangles, count


def flag_count():
    assert len(set(GROUP)) == 2106
    assert Counter(z.bit_count() for z, _, _ in ROWS) == {0:1, 6:351, 9:390, 12:351}
    assert len(BLOCKS) == 741
    data = {}
    for h, a, weight in sections():
        tag = (h, a.bit_count())
        n, p, t, f = data.get(tag, (0, 0, 0, 0))
        starts, triangles, number = extensions(h, a)
        data[tag] = (n+1, p+starts, t+triangles, f+weight*number)
    assert data == {
        (847189, 12): (1, 1, 0, 0),
        (847189, 11): (2, 24, 52, 0),
        (847189, 10): (12, 792, 1008, 18954),
        (847189, 9): (38, 8360, 9, 9126),
        (511, 9): (1, 455, 6, 234),
        (277315, 9): (1, 455, 0, 0),
    }
    for (h, k), row in data.items():
        print("Section mask, occupancy, patterns, prefixes, triangles, labelled flags:", h, k, *row)
    return sum(row[-1] for row in data.values())


# A negative sign is indicated by a set bit. Others on the support are positive.
SIGNS = (
    (0x7000000, {12:0x2282000, 13:0x4504000, 14:0x1841000, 15:0x1490000, 16:0x2920000}),
    (0x7480040, {3:0x4780060, 5:0x3f00400, 12:0x7800000, 16:0x500420, 19:0x3211408}),
    (0x2980018, {3:0x3c00000, 4:0x5c0c400, 7:0x4084008, 14:0x5400008, 15:0x1880010}),
)


def check_zero(t, n):
    assert not n & ~t
    for j in range(7):
        assert sum(sign(1 << i, n)*COLS[i][j] for i in F if t & (1 << i)) % 3 == 0


def exhibit():
    known = set()
    total = 0
    for deleted, (neg, cert), expected in zip(EX, SIGNS, [(234,9,40),(2106,10,4),(2106,10,5)], strict=True):
        s = ALL ^ mask(deleted)
        assert s.bit_count() == 15 and all(not top(s ^ b) for b in bits(s))
        orbit = {move(s, g) for g in GROUP}
        assert known.isdisjoint(orbit)
        known.update(orbit)
        frequencies = Counter((s & z).bit_count() for z in BLOCKS)
        k = max(frequencies)
        assert (len(orbit), k, frequencies[k]) == expected
        total += len(orbit)*frequencies[k]
        print("Exceptional deletions, orbit size, occupancy, maximizers, choices:",
              deleted, len(orbit), k, frequencies[k], tuple(cert))
        check_zero(s, neg)
        assert len(cert) == 5
        for i, n in cert.items():
            assert s & (1 << i)
            t = s ^ (1 << i)
            assert rank(gradient(t ^ j) for j in bits(t)) == 6
            check_zero(t, n)
    return total


MISSING = {
    2:"1111010", 9:"1212202", 15:"1202000", 16:"1210102", 17:"1010221",
    20:"1021011", 22:"1201221", 23:"1120222", 24:"0000000", 26:"1202220",
}


def sharp():
    s = ALL ^ mask(TIGHT)
    good = {12, 14, 19, 21, 25}
    assert s.bit_count() == 15 and s == mask(good) | mask(MISSING)
    assert all(top(s ^ (1 << i)) for i in good)
    assert len(good) == 5 and len(MISSING) == 10
    assert MISSING[24] == "0000000"
    for i, digits_y in MISSING.items():
        y = tuple(map(int, digits_y))
        assert len(y) == 7 and set(y) <= {0, 1, 2}
        assert numerator(s ^ (1 << i), y) == 0
    return len(good), len(TIGHT)


def changed_column():
    # Fourteen graph columns and a single exterior replacement at x=1.
    p = (8, 9, 12, 14, 16, 17, 19, 20, 21, 22, 23, 24, 25, 26)
    b = (1, 1, 0, 0, 2, 2, 1)
    t = mask(p)
    cols = [COLS[i] for i in p] + [b]
    assert b not in COLS
    assert min(14-(t & z).bit_count()+bool(dot(u, b)) for z, n, u in ROWS) == 5
    assert all(rank(g) == 4 for g in combinations(cols, 4))
    assert rank(COLS[i] for i in (8, 9, 20, 21, 26)) == 4
    assert numerator(t, b) == 0
    counts = [2*numerator(t ^ (1 << i), b) for i in p] + [numerator(t, (0,)*7)]
    assert counts == [2187*n for n in (14,14,10,8,8,10,10,10,4,12,14,8,6,16,10)]
    for i in range(15):
        rest = cols[:i] + cols[i+1:]
        assert any(rank(rest[j] for j in u) == 7 and
                   rank(v for j, v in enumerate(rest) if j not in u) == 7
                   for u in combinations(range(14), 7))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled")
    total = flag_count()
    assert total == exhibit() == 28314
    choices, deletions = sharp()
    changed_column()
    print("Labelled flags:", total, "sharp choices:", choices, "sharp deletions:", deletions)
