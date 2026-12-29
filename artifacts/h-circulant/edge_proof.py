"""Integer certificate for the width-128 polar W1A4 class in edge-proof.md."""

from hashlib import sha256
from itertools import combinations

N = 128
WORD = 0x4a3500296e72d94ccf9c364782abf20e
D = 1 << 64
K = (16, 18, 20, 22, 24)


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


def conv(a, b):
    return [sum(a[j] * b[(i-j) % N] for j in range(N)) for i in range(N)]


def reverse(a):
    return a[:1] + a[:0:-1]


def polar():
    # Generate a rational approximation. Only the final integer bounds matter.
    signs = [1 - 2*((WORD >> i) & 1) for i in range(N)]
    gram = conv(reverse(signs), signs)
    b = [D] + [0]*(N-1)
    for _ in range(12):
        h = conv(gram, conv(b, b))
        h[0] -= 3*N*D*D
        b = [(-t + N*D*D) // (2*N*D*D) for t in conv(b, h)]
    require(b == reverse(b), "symmetry")
    shift = b.copy()
    shift[0] -= D
    require(sum(map(abs, conv(shift, shift))) < D*D, "positive branch")
    v = conv(signs, b)
    residual = conv(reverse(v), v)
    residual[0] -= N*D*D
    error = (12*sum(map(abs, residual)) + N*D-1) // (N*D)
    require(0 < error < D // 10**12, "entry error")
    require(all(a*t > error for a, t in zip(signs, v)), "binary weight signs")
    require(20*(max(map(abs, v))+error) < 27*D, "entry maximum")
    print("entry error at most", error, "/", D)
    return [v[-i:] + v[:-i] for i in range(N)], signs, error


def classify(raw, q, radius, limit, reference=1):
    # Enclose every activation code, the integer dot product and final error.
    peak = max(map(abs, raw))
    require(peak > radius, "peak")
    half = 9*peak
    width = 2*half
    margin = 257*radius
    dot = 0
    for y, sign in zip(raw, q):
        z = 140*abs(y) + half
        if z >= 7*width:
            code = 7
            require(z - 7*width > margin, "clip boundary")
        else:
            code, offset = divmod(z, width)
            require(margin < offset < width-margin, "round boundary")
        dot += sign*(code if y >= 0 else -code)
    target = 70*N*D*reference
    gap = abs(9*dot*peak - target)
    uncertainty = 9*abs(dot)*radius
    low = max(0, gap-uncertainty)
    high = gap+uncertainty
    require(limit*high**2 < target**2 or limit*low**2 > target**2, "error gate")
    return limit*high**2 < target**2


def succeeds(a, b, c, k, q, radius):
    for s, t in ((1, 1), (-1, -1), (1, -1), (-1, 1)):
        raw = [x+s*k*y+t*(32-k)*z for x, y, z in zip(a, b, c)]
        if classify(raw, q, radius, 200 if s == t else 50) != (s == t):
            return False
    return True


def forest(edges):
    label = list(range(N))
    keep, rest = [], []
    for i, j, k in edges:
        if label[i] == label[j]:
            rest.append((i, j, k))
        else:
            keep.append((i, j, k))
            label = [label[i] if x == label[j] else x for x in label]
    return keep, rest


def robust_edges(v, radius, edges, exponent):
    # The raw error in grid units is bounded by 33*radius + 1.35*D/2^exponent.
    scale = 20 * 2**exponent
    cutoff = 257 * (33*radius*scale + 27*D)
    keep = []
    for i, j, k in edges:
        for s, t in ((1, 1), (-1, -1), (1, -1), (-1, 1)):
            u = [abs(x+s*k*y+t*(32-k)*z) for x, y, z in zip(v[0], v[i], v[j])]
            half = 9*max(u)
            if any(abs(140*a - half*min(13, 2*((70*a)//half)+1))*scale <= cutoff
                   for a in u):
                break
        else:
            keep.append((i, j, k))
    return keep


def main():
    v, q, radius = polar()
    edges = []
    for k in K:
        raw = [1+s*k+t*(32-k) for s, t in ((1, 1), (-1, -1), (1, -1), (-1, 1))]
        codes = [min(7, (140*abs(y)+297)//594)*(1 if y >= 0 else -1) for y in raw]
        require(all((140*abs(y)+297) % 594 for y in raw) and sum(codes) == 0, "Walsh")
    for i, j in combinations(range(1, N), 2):
        for k in K:
            if succeeds(v[0], v[i], v[j], k, q, 33*radius):
                edges.append((i, j, k))
                break
    cal, test = forest(edges)
    counts = len(edges), len(cal), len(test), len(forest(test)[0])
    require(counts == (407, 123, 284, 114), "graph and ranks")
    require(test[0] == (4, 77, 16) and {(4, 49), (1, 49), (1, 77)}
            <= {(i, j) for i, j, _ in cal}, "first cycle")
    trace = sha256("".join(f"{i},{j},{k}\n" for i, j, k in edges).encode()).hexdigest()
    require(trace == "37049be30f844d140409ae4b121760fdf1ba405ec2cb0b0a2f78cc4ba07d3889",
            "ordered edges")
    print("edges, calibration, test, test rank", counts)
    print("first held out", test[0], "edge SHA-256", trace)
    require(20*(min(map(abs, v[0]))-radius) > 13*D, "weight margin")
    require(robust_edges(v, radius, edges, 20) == edges, "full graph radius")
    stable = robust_edges(v, radius, edges, 10)
    fit, held = forest(stable)
    require((len(stable), len(fit), len(held)) == (254, 123, 131), "larger radius")
    print("larger radius, edges, calibration, test", len(stable), len(fit), len(held))
    # Agreement at (78, 123, 18) fails at x + e₀/1024. Scale numerator by 1024.
    require((78, 123, 18) in test and (78, 123, 18) not in stable, "radius witness")
    raw = [1025*a - 1024*(18*b + 14*c) for a, b, c in zip(v[0], v[78], v[123])]
    # The perturbed reference is 1025/1024, so this is relative to 1025.
    require(not classify(raw, q, (33*1024+1)*radius, 100, 1025), "severe witness")


if __name__ == "__main__":
    main()
