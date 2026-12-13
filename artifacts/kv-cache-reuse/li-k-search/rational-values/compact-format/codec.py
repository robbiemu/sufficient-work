"""Finite floating-point packets for 128 rational attention coordinates."""

from fractions import Fraction


DIMENSION = 128
FRACTION_BITS = 10
BIN_SIZE = 1 << FRACTION_BITS


def dyadic(exponent):
    if exponent >= 0:
        return Fraction(1 << exponent)
    return Fraction(1, 1 << -exponent)


def rank_limit(b):
    if not isinstance(b, int) or b < 1:
        raise ValueError("value width must be a positive integer")
    return BIN_SIZE * (2 * b + 11)


def field_width(b):
    return (2 * rank_limit(b)).bit_length()


def floor_log2(positive):
    exponent = positive.numerator.bit_length() - positive.denominator.bit_length()
    return exponent - (positive < dyadic(exponent))


def magnitude_rank(b, nonnegative):
    """Clamp and round to nearest, breaking ties toward an even magnitude rank."""
    maximum = rank_limit(b)
    value = Fraction(nonnegative)
    if value < 0:
        raise ValueError("magnitude must be nonnegative")
    if not value:
        return 0
    exponent = floor_log2(value)
    if exponent >= b:
        return maximum
    first_exponent = -b - 10
    if exponent < first_exponent:
        return round(value / dyadic(first_exponent - FRACTION_BITS))
    significand = round(value / dyadic(exponent - FRACTION_BITS))
    return BIN_SIZE * (exponent - first_exponent) + significand


def encode_coordinate(b, rational):
    value = Fraction(rational)
    rank = magnitude_rank(b, abs(value))
    if not rank:
        return 0
    return 2 * rank - (value > 0)


def decode_coordinate(b, code):
    maximum = rank_limit(b)
    if not isinstance(code, int) or not 0 <= code <= 2 * maximum:
        raise ValueError("unused or invalid coordinate code")
    if not code:
        return Fraction(0)
    rank = (code + 1) // 2
    if rank < BIN_SIZE:
        magnitude = rank * dyadic(-b - 20)
    elif rank == maximum:
        magnitude = dyadic(b)
    else:
        bin_number, fraction = divmod(rank - BIN_SIZE, BIN_SIZE)
        exponent = -b - 10 + bin_number
        magnitude = (BIN_SIZE + fraction) * dyadic(exponent - FRACTION_BITS)
    return magnitude if code % 2 else -magnitude


def width_header(b):
    rank_limit(b)
    header = bytearray()
    while b >= 128:
        b, digit = divmod(b, 128)
        header.append(128 + digit)
    header.append(b)
    return bytes(header)


def read_width_header(frame):
    b = 0
    for index, byte in enumerate(frame):
        b |= (byte & 127) << (7 * index)
        if byte < 128:
            if b == 0 or (index > 0 and byte == 0):
                raise ValueError("noncanonical or zero value-width header")
            return b, index + 1
    raise ValueError("truncated value-width header")


def encode_head(b, coordinates):
    if len(coordinates) != DIMENSION:
        raise ValueError("a head needs 128 coordinates")
    width = field_width(b)
    payload = 0
    for value in coordinates:
        payload = (payload << width) | encode_coordinate(b, value)
    return width_header(b) + payload.to_bytes(DIMENSION * width // 8, "big")


def decode_head(frame):
    b, offset = read_width_header(frame)
    width = field_width(b)
    if len(frame) - offset != DIMENSION * width // 8:
        raise ValueError("incorrect coordinate payload length")
    payload = int.from_bytes(frame[offset:], "big")
    coordinates = []
    for _ in range(DIMENSION):
        payload, code = divmod(payload, 1 << width)
        coordinates.append(decode_coordinate(b, code))
    return b, list(reversed(coordinates))
