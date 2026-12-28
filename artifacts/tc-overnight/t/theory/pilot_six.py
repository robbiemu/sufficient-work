"""Integer certificate for the six-neighbor uniform Kendall pilot."""
from fractions import Fraction
from itertools import combinations
from math import comb


# Each entry gives n, m, D, r, T, rows W[d][7:d+1] starting with d=7,
# gamma and the three coefficient arrays f, g, h indexed from d=0.
# All values are integers. The pilot itself only checks sampled degrees.
CERTIFICATES = (
    (60, 259, 16, 750, 242, (
        (100,),
        (100, 100,),
        (100, 100, 100,),
        (100, 100, 100, 100,),
        (100, 100, 100, 100, 100,),
        (100, 100, 100, 100, 100, 100,),
        (100, 100, 100, 100, 100, 100, 100,),
        (100, 100, 100, 100, 100, 100, 100, 100,),
        (100, 100, 100, 100, 100, 100, 100, 100, 100,),
        (100, 100, 100, 100, 100, 100, 100, 100, 100, 100,),
    ), -419705,
     (0, 184638521, -5527639, -4279134, 24583889, -1669213, 6807405, 2017047,
      1727390, 4092909, 8863379, 14223499, 6632876, 3016607, 26697592, 25880041,
      26033914),
     (0, 14044829, -113383, -24151, 2442269, -362391, -826, 347280,
      113383, 475253, 876977, 562163, 259856, -26553, 1689922, 1663604,
      1536656),
     (357176, -67749, -453324, -385093, -54493, -230890, -45656, -38887,
      -56475, -116635, -221372, -198822, 216414, 463788, -291441, -87406,
      -91824)),
    (61, 319, 19, 370, 741, (
        (100,),
        (100, 100,),
        (100, 100, 100,),
        (100, 100, 100, 100,),
        (100, 100, 100, 100, 100,),
        (100, 100, 100, 100, 100, 100,),
        (100, 100, 100, 100, 100, 100, 100,),
        (100, 100, 100, 100, 100, 100, 100, 100,),
        (100, 100, 100, 100, 100, 100, 100, 100, 100,),
        (100, 100, 100, 100, 100, 100, 100, 100, 100, 100,),
        (100, 100, 100, 100, 100, 100, 100, 100, 100, 100, 100,),
        (100, 100, 100, 100, 100, 100, 100, 100, 100, 100, 100, 100,),
        (100, 100, 100, 100, 100, 100, 100, 100, 100, 100, 100, 100, 100,),
    ), -236212,
     (0, 79526112, 37583654, -1662851, 15620883, 10718392, 2504325, 670762,
      1520877, 3580890, 6451117, 9004353, 9855941, 10079541, 5921905, 13233318,
      2376083, 9248448, 6051279, 3175093),
     (0, 291408, 2280564, 125603, 1092789, 291408, 463428, 151279,
      149038, 342607, 401758, 536395, 619717, 518291, 210983, 650284,
      -151907, 329644, -163365, -291408),
     (150641, 3768, -15263, -125214, -60939, -88671, -32355, -99334,
      -111721, -292426, -414764, -378020, -171268, -413038, 148133, -444201,
      344930, -397280, 200979, 327304)),
    (62, 380, 21, 184, 1553, (
        (73,),
        (77, 92,),
        (82, 98, 108,),
        (87, 104, 115, 124,),
        (93, 110, 122, 131, 139,),
        (98, 117, 130, 139, 147, 154,),
        (105, 124, 138, 148, 156, 164, 170,),
        (111, 132, 146, 157, 166, 174, 181, 187,),
        (118, 140, 155, 167, 176, 184, 192, 198, 204,),
        (125, 149, 165, 177, 187, 196, 204, 211, 217, 223,),
        (133, 158, 175, 188, 199, 208, 216, 224, 230, 236, 242,),
        (141, 168, 186, 200, 211, 221, 230, 237, 244, 251, 257, 263,),
        (150, 178, 197, 212, 224, 235, 244, 252, 260, 266, 273, 279, 285,),
        (159, 189, 209, 225, 238, 249, 259, 268, 276, 283, 290, 296, 302, 308,),
        (169, 201, 222, 239, 253, 264, 275, 284, 293, 300, 308, 314, 321, 327, 333,),
    ), -404547,
     (0, -2504465, 64196969, -1704215, 6980836, 11343034, 5471845, 57181,
      1293904, 2406362, 5121389, 8826208, 12938982, 16532218, 21035379, 24164423,
      16191996, 15161635, 26259652, 15679938, 17696595, 21375675),
     (0, -2504465, 59752, -568072, 1285487, 1522881, 59752, 74400,
      182259, 283172, 400056, 528425, 703535, 834212, 948610, 993202,
      513182, 309861, 653792, 3887, -64469, -59752),
     (269839, 42590, 41698, 53985, -54234, 48315, 50521, 20753,
      7998, -76633, -202225, -362808, -418993, -479507, -626850, -734595,
      -43199, 54603, -652120, 119667, 86592, -213)),
    (63, 442, 22, 94, 2325, (
        (66,),
        (125, 137,),
        (114, 124, 132,),
        (94, 107, 117, 120,),
        (83, 99, 110, 118, 125,),
        (73, 79, 84, 89, 93, 119,),
        (71, 75, 77, 79, 81, 80, 127,),
        (79, 80, 81, 81, 82, 83, 84, 24,),
        (100, 101, 101, 101, 101, 100, 100, 116, 178,),
        (113, 134, 148, 159, 168, 176, 183, 189, 195, 200,),
        (119, 142, 157, 169, 179, 187, 194, 201, 207, 212, 218,),
        (127, 151, 167, 179, 190, 199, 206, 213, 220, 226, 231, 236,),
        (135, 160, 177, 191, 201, 211, 219, 227, 233, 240, 245, 251, 256,),
        (143, 170, 188, 202, 214, 224, 233, 241, 248, 254, 261, 266, 272, 277,),
        (152, 181, 200, 215, 227, 238, 247, 255, 263, 270, 277, 280, 280, 280, 280,),
        (211, 223, 237, 252, 269, 280, 280, 280, 280, 280, 280, 280, 280, 280, 280, 280,),
    ), -311880,
     (0, 98935161, -3375615, 21854268, 12224528, 6449548, 2601949, 408542,
      1888586, 4453643, 6033541, 7889949, 5564054, 6700926, 7370963, 10317494,
      16626985, 15259455, 18913804, 18170088, 12318897, 16730429, 14382424),
     (0, 5396075, -94059, 1730571, 52648, 972116, 445073, 68011,
      264436, 524546, 453799, 376290, 302962, 382074, 335073, 425971,
      591494, 456540, 488100, 388112, 74559, 164353, -52648),
     (207273, 62415, -77315, 76737, 83899, 91060, 98222, 98403,
      48074, -32276, -96834, -168386, -217137, -196194, -207140, -293080,
      -268395, -181830, -526428, -495758, 5305, -258806, -9017)),
    (64, 505, 22, 50, 3003, (
        (59,),
        (133, 147,),
        (116, 129, 139,),
        (71, 84, 93, 100,),
        (75, 89, 99, 106, 112,),
        (56, 66, 76, 85, 95, 110,),
        (56, 64, 72, 79, 86, 92, 99,),
        (57, 60, 63, 68, 73, 81, 84, 135,),
        (63, 68, 75, 84, 96, 112, 133, 132, 121,),
        (81, 84, 87, 92, 99, 107, 119, 127, 145, 179,),
        (97, 100, 105, 112, 122, 135, 152, 174, 200, 202, 197,),
        (125, 130, 137, 145, 155, 168, 185, 206, 221, 209, 209, 213,),
        (121, 144, 160, 172, 181, 190, 197, 204, 210, 216, 221, 226, 230,),
        (129, 153, 170, 182, 193, 202, 210, 217, 223, 229, 235, 240, 245, 249,),
        (137, 163, 180, 193, 205, 214, 222, 230, 237, 243, 249, 255, 260, 265, 269,),
        (201, 210, 220, 232, 247, 264, 280, 280, 280, 280, 280, 280, 280, 280, 280, 280,),
    ), -343856,
     (0, 120327437, 12713702, 26728878, -6166040, 7958883, 2671439, -672186,
      1135370, 2988865, 2251740, 5436803, 3276055, 4710089, 3834125, 5850910,
      7081221, 9072971, 11380964, 13794584, 11528350, 12328586, 14308553),
     (0, 6492736, 1381794, 1985393, -175555, 910780, -193229, -157274,
      265763, 143707, 110428, 302325, 225016, 236016, 183037, 233911,
      255626, 282232, 310519, 325686, 215683, 198117, 175555),
     (-570356, 134942, 226381, 154306, -237923, 64046, 81981, 92294,
      87452, 39058, 53604, -26244, -9590, -1158, 36847, 45724,
      28440, -23754, -71046, -165695, -101815, -168645, -240795)),
)


def choose(n, k):
    return comb(n, k) if 0 <= k <= n else 0


def first_two(n, b, w):
    """Sums of the score and squared score for one vertex of degree d."""
    d = len(w) - 1
    u = v = 0
    for x, score in enumerate(w):
        count = choose(d, x) * choose(n - 1 - d, b - 1 - x)
        u += count * score
        v += count * score**2
    return u, v


def product(n, b, wi, wj, e, c):
    """Sum of products for two vertices with adjacency e and c common neighbors."""
    li = len(wi) - 1 - e - c
    lj = len(wj) - 1 - e - c
    rest = n - 2 - c - li - lj
    total = 0
    for x in range(c + 1):
        for y in range(li + 1):
            a = choose(c, x) * choose(li, y) * wi[e + x + y]
            if a:
                for z in range(lj + 1):
                    total += (a * choose(lj, z) * wj[e + x + z]
                              * choose(rest, b - 2 - x - y - z))
    return total


def potential(n, m, gamma, f, g, h, i, j, e, c):
    def side(d, other):
        return (f[d] * ((n - 1) * e - d)
                + g[d] * (n - 1) * (c - e * (other - 1))
                + h[d] * ((n - 1) * other - (2 * m - d)))

    return gamma * (n * (i + j) - 4 * m) + side(i, j) + side(j, i)


def verify():
    b = 32
    prev = Fraction(1)
    for n, m, D, r, T, rows, gamma, f, g, h in CERTIFICATES:
        assert m == 505 - comb(64, 2) + comb(n, 2)
        assert len(f) == len(g) == len(h) == D + 1
        assert T > 0 and 0 < r < 1000 and 2 * D <= n - 2
        w = [(0,) * (d + 1) for d in range(7)] + [(0,) * 7 + row for row in rows]
        assert list(map(len, w)) == list(range(1, D + 2))
        assert all(score > 0 for row in rows for score in row)
        L = comb(n, b)
        alpha = Fraction(r, 1000)
        included = sum(choose(D + 1, x) * choose(n - 2 - D, b - 1 - x)
                       for x in range(7))
        high = (comb(n - 1, b) * prev + included) / L
        assert high < alpha
        # Multiplying each moment expression by scale * L^2 clears denominators.
        scale = n * (1000 - r)
        moments = [first_two(n, b, row) for row in w]
        diag = [scale * (v * L - u**2) - 2 * n * r * T * u * L + r * T**2 * L**2
                for u, v in moments]
        checked = 0
        smallest = None
        for i in range(D + 1):
            for j in range(i, D + 1):
                for e in (0, 1):
                    for c in range(i - e + 1):
                        joint = product(n, b, w[i], w[j], e, c)
                        cov = joint * L - moments[i][0] * moments[j][0]
                        left = diag[i] + diag[j] + 2 * (n - 1) * scale * cov
                        rhs = potential(n, m, gamma, f, g, h, i, j, e, c)
                        slack = scale * L**2 * rhs - 10000 * left
                        assert slack > 0, (n, i, j, e, c)
                        smallest = slack if smallest is None else min(smallest, slack)
                        checked += 1
        prev = alpha
        print(n, m, D, alpha, "large degree", high, "pair checks", checked,
              "minimum scaled slack", smallest)
    assert [entry[0] for entry in CERTIFICATES] == list(range(60, 65))
    assert prev == Fraction(1, 20)


def small_graphs():
    """Directly check the moment sums and potential identity on every five-vertex graph."""
    n, b = 5, 4
    pairs = list(combinations(range(n), 2))
    subsets = [set(s) for s in combinations(range(n), b)]
    w = [[0 if x < 2 else d + 3 * x for x in range(d + 1)] for d in range(n)]
    coeff = (7, [i**2 for i in range(n)], [3 * i - 5 for i in range(n)],
             [2**i for i in range(n)])
    for mask in range(1 << len(pairs)):
        adj = [set() for _ in range(n)]
        for k, (i, j) in enumerate(pairs):
            if mask >> k & 1:
                adj[i].add(j)
                adj[j].add(i)
        val = []
        for i in range(n):
            wi = w[len(adj[i])]
            y = [wi[len(s & adj[i])] if i in s else 0 for s in subsets]
            assert first_two(n, b, wi) == (sum(y), sum(x**2 for x in y))
            val.append(y)
        total = 0
        for i, j in pairs:
            a, d = len(adj[i]), len(adj[j])
            e, c = int(i in adj[j]), len(adj[i] & adj[j])
            z = sum(x * y for x, y in zip(val[i], val[j]))
            assert product(n, b, w[a], w[d], e, c) == z
            total += potential(n, mask.bit_count(), *coeff, a, d, e, c)
        assert total == 0
    print("small graphs", 1 << len(pairs), "subsets per graph", len(subsets))


def degrees(order):
    assert sorted(order) == list(range(len(order)))
    d = [0] * len(order)
    for i, j in combinations(order, 2):
        if i > j:
            d[i] += 1
            d[j] += 1
    return d


def occupancy(blocks, size, cap):
    counts = [1] + [0] * 32
    for _ in range(blocks):
        counts = [sum(choose(size, x) * counts[k - x] for x in range(min(k, cap) + 1))
                  for k in range(33)]
    return Fraction(counts[32], comb(64, 32))


def examples():
    sample = [8 * i + 2 * j + k for i in range(4) for j in reversed(range(4))
              for k in range(2)]
    d = degrees(sample)
    assert d == [6] * 32
    print("passing sample", sum(d) // 2, "edges with maximum degree", max(d))
    order = [63, 62, 61, 60] + [10 * i + j for i in range(6) for j in reversed(range(10))]
    d = degrees(order)
    assert d == [13] * 60 + [63] * 4 and sum(d) == 2 * 516
    lower = occupancy(6, 10, 8)
    assert lower > Fraction(1, 20)
    print("degree seven witness", sum(d) // 2, "edges, pass probability", lower)
    print("eight reversed eights, degree six pass probability", occupancy(8, 8, 7))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    small_graphs()
    verify()
    examples()
