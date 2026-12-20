"""Optional larger power-of-two test. Run python3 -B tensor_power_check.py.

The 32-bit words give the rows of a switched Walsh factor, column 0 at
the low bit. The quadratic evaluation space on each factor is precisely
the space of even-weight functions. In the greedy score argument it
suffices to hit two-point sets in each of two blocks. At a nonzero shift
the passing set contains 0 and the shift, and the failing set has even
cardinality as translation pairs up the passing points. There are no
nonzero periods. Thus degree four suffices for the score comparison.
"""

from tensor_check import basis, check, features, product, verify_factor


def main():
    words = """
    03303003 c5a3c5a3 cffcfccf 66660aaf faa0faa0 5f0a5f0a 5c355c35 3c9696c3
    f5509999 50fa50fa 53c553c5 99669966 0ff00ff0 ca53ca53 693cc369 69966996
    ffaa0055 5a00a5ff 3333cccc 99990aaf 050afaf5 a0a05f5f 69c33c69 69699696
    0aaf9999 af0550fa cc3333cc 66999966 f33f3ff3 55a5aa5a 3ff3f33f 3c6969c3
    """
    A = [[int(word, 16) >> j & 1 for j in range(32)] for word in words.split()]
    verify_factor(A, (1, 1))
    for M in (A, list(zip(*A))):
        lines = [
            sum(
                (b ^ row[0] ^ c ^ M[0][0]) << j
                for j, (b, c) in enumerate(zip(row, M[0]))
            )
            for row in M
        ]
        chosen, reduce = basis(lines)
        assert len(chosen) == 12
        rows = list(features([reduce(x)[1] for x in lines], 12, 2))
        total = 0
        for x in rows:
            total ^= x
        assert total == 0 and len(basis(rows)[0]) == 31
    stats = check("power-of-two square", product(A, A), 32, 5)
    assert stats["dense", 32] == 2 and stats["rank", 1024, 24] == 1


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable exact checks")
    main()
