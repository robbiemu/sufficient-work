"""Attention on integer lattice Q/K and native BF16 values, given exact range sums.

All signed integer coordinates use units of 2^-133. The range oracle supplies
counts and signed sums of values in these units. The query's only other cache
input is the serialized prefix header. Run imports from the repository root.
"""
from bucket import DIM, STEP, ZEROS
from range_tree import decode, packet
from terminal import _emit, _slow_coefficient


EMPTY_HEADER = packet((0, 0))


def integer_row(row):
    row = tuple(row)
    if len(row) != DIM or any(type(x) is not int for x in row):
        raise ValueError("expected 128 signed Python integers in units of 2^-133")
    return row


def magnitude_bits(row):
    return max(abs(x).bit_length() for x in row)


def extend_header(publication, keys):
    """Charge reads of the old header and incoming keys, and the new header write."""
    n, key_bits = decode(publication)
    for key in keys:
        key_bits = max(key_bits, magnitude_bits(integer_row(key)))
        n += 1
    return packet((n, key_bits))


def head(publication, query, ge):
    """Buy this prefix's header, then call ge(q, T) for the inclusive dot >= T."""
    n, key_bits = decode(publication)
    if n <= 0:
        raise ValueError("attention requires a nonempty prefix")
    q = integer_row(query)
    query_bits = magnitude_bits(q)
    radius = 1 << (7 + key_bits + query_bits)
    low, high = -radius, radius
    maximum_probes = 0
    while high - low > 1:
        middle = (low + high) // 2
        count, _ = ge(q, middle)
        maximum_probes += 1
        if count:
            low = middle
        else:
            high = middle
    maximum = low

    precision = n.bit_length() + 24
    previous_count, previous_sums = 0, ZEROS
    total = 0
    numerator = [0] * DIM
    bins = []
    for j in range(96 * precision):
        count, sums = ge(q, maximum - (j + 1) * STEP + 1)
        assert previous_count <= count <= n
        if count > previous_count:
            coefficient = _slow_coefficient(-(j + 1) * STEP, precision)
            size = count - previous_count
            bins.append((j, size, coefficient))
            total += coefficient * size
            for i, (current, previous) in enumerate(zip(sums, previous_sums)):
                numerator[i] += coefficient * (current - previous)
        else:
            assert sums == previous_sums
        previous_count, previous_sums = count, sums
        if count == n:
            break
    assert bins[0][0] == 0 and total > 0
    return _emit(numerator, total), dict(
        maximum=hex(maximum), key_bits=key_bits, query_bits=query_bits,
        maximum_probes=maximum_probes, bin_probes=j + 1, precision=precision,
        header_B=len(publication), bins=bins, tail=n - previous_count,
        weighted_count=hex(total),
    )

