# Independent review of growing key and query precision

**Verdict — supports the corollary.** For a nonempty append-only prefix with 128-dimensional integer-lattice keys and queries, finite BF16 values and a fixed number of heads, the paid range sums suffice to certify the returned FP32 result within 0.036 times the original attention-weighted value RMS on every head. Worst-case query work and backing-line accesses are sublinear in the number of rows when the key and live-query bit lengths grow at a fixed polylogarithmic rate. The lattice spacing stays at \(2^{-133}\). [Statement](../../precision.md) · [K settlement criterion](../../../../../../../investigation/6ff60e91-f7a4-4257-ba96-5232ea94e392.md#what-would-settle-it)

## Arithmetic and access costs

For one head let \(b_q\) denote its live magnitude width. Taking absolute values in the 128-term dot product gives the strict bracket \((-R,R)\) with \(R=2^{7+b_K+b_q}\), including either zero-width case. The initial bracket has integer length \(2^{8+b_K+b_q}\), so bisection takes exactly \(8+b_K+b_q\) probes. Using the largest query width across heads gives an upper bound for each. The writer reads the incoming key, updates the published maximum width and charges the header read and write. A query buys the header and the matching forest directory. These operations require no future precision schedule.

The node's sample and ambient dimension have fixed bounds independent of the inputs. Determinants for stored vertices have \(O_{128}(1+b_K)\) bits. After subtracting the constant-coordinate dot and clearing rational denominators in a simplex system, the entries and determinants used by a query have \(O_{128}(b+\log(n+1))\) bits. The checked separator count still bounds the population of mixed children by half. The original exponent therefore applies, with polynomial bit work and line accesses per visit. The bound includes pointers that span lines, calls for the maximum and every bin, source offsets, and FP32 emission. Building the forest charges rereads of the actual variable-width source on carries. The expected prefix construction bound uses fresh builder randomness on a fixed input history and can charge all preceding work at that prefix's greatest key width. Distinct keys \((i,0,\ldots,0)\) for \(1\le i\le n\) are admitted. [Tree proof](../../proof.md#a-paid-halfspace-query)

The inclusive threshold \(A-(j+1)h+1\) selects the exclusive upper deficit endpoint exactly. An arbitrary common score shift cancels before coefficient evaluation. Each retained row loses at most \(w_i/64+2^{1-p}\) and the omitted tail satisfies the same bound. Centering at the dense mean, then applying the native value lower-magnitude bound to FP32 subnormal rounding, gives the original factor below 0.036. When the original RMS vanishes, all values are zero. These arguments bound unread rows through their purchased signed sums and the tail bound. [Output proof](../../proof.md#actual-fp32-certificate)

## Independent checks

With CPython 3.12.16 and NumPy 2.3.5 on x86-64 Linux, the following command from the repository root reproduced the entire frozen receipt, including the directed dense-RMS enclosures.

~~~sh
P=artifacts/kv-cache-reuse/rolling-pilots/length-scaled-regions/paid-query
python3 -B "$P/check_precision.py"
~~~

I also checked two cases beyond the supplied fixture. The first uses a two-coordinate packed tree and a negative query coordinate. Put \(B=2^{301}\), \(h=2^{263}\), \(Q=(-B,B+1)\), and pad all inputs with zeros. The four keys in the order shown below give a full, checked arrangement when all four are sampled. The products have over 600 bits before cancellation.

| Key | Integer dot | First value coordinate |
| --- | --- | --- |
| \((B,B)\) | \(B\) | −1 |
| \((B+h,B+h)\) | \(B+h\) | +1 |
| \((2B+1,2B)\) | \(B\) | −1 |
| \((2B+h,2B+h-1)\) | \(B+h-1\) | +1 |

All 615 range answers matched independent enumeration of the four exact dots and value sums. The reader made 613 maximum probes and two bin probes, with 606 calls to its simplex routine. The arrangement had 31 vertices and its largest denominator used 303 bits. The two occupied bins contained two rows each. The emitted first word `0x3bb50478` was the nearest FP32 word to the exact rational \((c_0-c_1)/(c_0+c_1)\), checked against both adjacent words. Every other coordinate was zero.

For the second case, every key coordinate was \(2^{271}-1\), and every query coordinate was \(+(2^{541}-1)\) or every coordinate was \(-(2^{541}-1)\). A singleton exact oracle produced the 819-bit dot on each side of zero. Both queries needed exactly 820 maximum probes and one bin probe and emitted the singleton's value \(+1\).

<details>
<summary>Replay the two independent cases from the repository root</summary>

~~~sh
python3 -B - <<'PY'
from collections import Counter
from fractions import Fraction
from pathlib import Path
import struct
import sys

p = Path("artifacts/kv-cache-reuse/rolling-pilots/length-scaled-regions/paid-query")
sys.path.insert(0, str(p.resolve()))
from geometry import attempt
from precision import EMPTY_HEADER, extend_header, head
from range_tree import Reader, packet

zero = (0,) * 128
one = (1 << 133,) + zero[1:]
minus = (-(1 << 133),) + zero[1:]
def dot(x, y):
    return sum(a * b for a, b in zip(x, y))

B, h = 1 << 301, 1 << 263
pairs = ((B, B), (B+h, B+h), (2*B+1, 2*B), (2*B+h, 2*B+h-1))
keys = tuple(k + zero[2:] for k in pairs)
values = (minus, one, minus, one)
q = (-B, B+1) + zero[2:]
scores = [dot(q, k) for k in keys]
assert scores == [B, B+h, B, B+h-1]
sample, pts, signs = attempt(Counter(pairs), pairs)
arena = bytearray()
def store(obj):
    raw = packet(obj)
    loc = len(arena) // 128, len(raw) // 128
    arena.extend(raw)
    return loc
children = tuple((signs[k], 1, v, store((1, full, 1, v)))
                 for k, full, v in zip(pairs, keys, values))
bounds = tuple((min(col), max(col)) for col in zip(*pairs))
pts_wire = tuple(tuple((x.numerator, x.denominator) for x in z) for z in pts)
root = store((2, zero, (0, 1), bounds, sample, pts_wire, children))
reader = Reader(packet((4, ((0, 4, root),))), {0: bytes(arena)}, ())
def checked(query, t):
    inds = [i for i, s in enumerate(scores) if s >= t]
    ans = reader.ge(query, t)
    assert ans == (len(inds), tuple(sum(values[i][j] for i in inds) for j in range(128)))
    return ans
publication = extend_header(EMPTY_HEADER, keys)
out, r = head(publication, q, checked)
assert int(r["maximum"], 16) == B+h
assert [(j, n) for j, n, c in r["bins"]] == [(0, 2), (1, 2)]
assert r["maximum_probes"] == 8 + 303 + 302 and r["bin_probes"] == 2
ca, cb = (c for j, n, c in r["bins"])
y = Fraction(ca-cb, ca+cb)
word = int(out.view("<u4")[0])
def f(w):
    return Fraction.from_float(struct.unpack("<f", struct.pack("<I", w))[0])
assert word == min(range(word-1, word+2), key=lambda w: (abs(f(w)-y), w % 2))
assert word and not any(out.view("<u4")[1:]) and reader.bill["simplexes"] > 0
print(r["maximum_probes"], r["bin_probes"], reader.bill["simplexes"], len(pts),
      max(x.denominator.bit_length() for z in pts for x in z), hex(word))

k = ((1 << 271) - 1,) * 128
for sign in (-1, 1):
    q = (sign * ((1 << 541) - 1),) * 128
    score = dot(q, k)
    def saturated(query, t):
        return (1, one) if score >= t else (0, zero)
    out, r = head(extend_header(EMPTY_HEADER, (k,)), q, saturated)
    assert int(r["maximum"], 16) == sign * 128 * ((1 << 271)-1) * ((1 << 541)-1)
    assert (r["maximum_probes"], r["bin_probes"]) == (820, 1)
    assert int(out.view("<u4")[0]) == 0x3f800000
    print(sign, score.bit_length(), r["maximum_probes"], r["bin_probes"])
PY
~~~

</details>

## Trust and scope

The published width and halfspace directory must come from the same correctly constructed prefix. On the two-row example in the statement, I supplied the exact range oracle with a deliberately stale 261-bit key bound. It returned FP32 zero after 570 maximum probes. The matching 301-bit header returned FP32 +1 after 610. Both headers reported the correct row count of two. A checker relies on the trusted snapshot and can obtain the signed sums omitted from the diagnostic by replaying the paid queries.

The executable extension implements the header and reduction against an exact range oracle. The supplied packed test builds small one-coordinate trees. My additional packed test exercises two variable coordinates. The general variable-width writer and source layout are covered constructively by the storage and work analysis. The stock native writer and its raw-leaf decoder accept BF16 source words. The original \(512n\) B dense comparison applies to native K/V. Variable-width keys require their encoded source bytes.

This meets K's literal criterion as a constructive upper bound for the stated inputs, 128 B access unit, trusted metadata and headwise error metric. A matching lower bound and finite-length serving speed remain open for this construction. Li's Appendix A.9 asks for control of the Horvitz–Thompson contribution of missed *sampled hits*, with a high-probability recall condition and adjusted confidence intervals. The range reader buys unperturbed counts and signed sums. Li's candidate-generation problem remains open. [Li, Proposition 2 and its following paragraph](https://arxiv.org/html/2610.24991v1#A1.SS9)

## Reviewed revision

The review used the working tree based on `270138c483359d419b4f6c293ce26c0d62b91a5b`. The manuscript hash covers the bytes from the growing-precision subsection command up to, and excluding, the following section command.

| Item | SHA-256 |
| --- | --- |
| [Statement](../../precision.md) | `8d46dd1d596cf24767d3caa351a83bfff091007f0f673ae2db88004d7b65ac25` |
| [Header and head](../../precision.py) | `0c5a329e794db3a8b7decf02e61b78ba2881dc4099ceef7c1ed5fdd340da4667` |
| [Author's check](../../check_precision.py) | `d9a32306b90e6fbb7aa36d40e36272ad42ce7b63f14d8a9b19263572796d2a4b` |
| [Frozen receipt](../../evidence/precision.json) | `1ce46f9682c27ff39a957bdb0325c19db6fa16b5215773371e1a3a17b91c101f` |
| [Base proof](../../proof.md) | `ee6e6fbf8010fa8510e5ae33eb4bf0cf2eddf46edada0f32b6122ebc322ff188` |
| [Geometry](../../geometry.py) | `558492d654ae2aa85807b69f9a53185816259720fdfbb4c55f972bec42490590` |
| [Packed reader](../../range_tree.py) | `5d60f82913809d1ec5fc48bef20a5af2261cbe0cbf7f86ce1fb3cecb6087e3b3` |
| [Coefficient and emission routines](../../../dyadic/terminal.py) | `18bbdf81ab6c3643892d81c7345eaf534eb40adb9972b3b01d525183e5ac594d` |
| [Manuscript subsection](../../../../../../../drafts/certified-attention-from-integer-halfspace-sums.tex) | `e29b5c577b4aae358e857e3ae8a38ca7760968b6d35521c91edcf0f3b9681516` |
