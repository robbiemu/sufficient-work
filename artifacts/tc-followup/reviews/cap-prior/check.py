"""Floating-point cross-check of the two thresholds used by the 128-mode decoder."""
from math import acos, atan2, cos, degrees, pi, radians, sin, sqrt


vertex_dot = 1 / sqrt(5)
vertex_center_dot = sqrt((1 + 2 * vertex_dot) / 3)
center_dot = sqrt(5) / 3
axis_weight = (1 - vertex_center_dot) / (vertex_center_dot - vertex_dot)
height = (1 + axis_weight * vertex_dot) / sqrt(
    1 + 2 * axis_weight * vertex_dot + axis_weight**2
)
weight = 2 * ((1 + vertex_center_dot) / (1 + center_dot) - 1)
target = 307 / 2000
target_height = sqrt(1 - target)
face_limit = (720 + 480 * weight) / 58


def base_angle(gap):
    half = radians(gap / 2)
    return degrees(atan2(cos(half), target_height * sin(half)))


def mixed_maximum(marks):
    # In the acute-plane case the two gaps carrying equal weights may be balanced.
    a, b = (2 if marks == 1 else 2 + 2 * weight), 2 + weight
    # With q = cos(x/2), stationarity becomes A*q**2 + B*q + C = 0.
    quadratic = b * target
    linear = a * target / 2
    constant = b * (1 - target) - a * (1 - target / 2)
    root = -2 * constant / (linear + sqrt(linear**2 - 4 * quadratic * constant))
    assert 0 < root < 1
    scores = []
    for x in (0, 2 * degrees(acos(root)), 180):
        y = 180 - x / 2
        scores.append(a * base_angle(x) + 2 * b * base_angle(y) - 180 - 64 * marks * weight)

    # The large-gap upper bound has a single interior minimum.
    for gap_sum in (0, 180):
        scores.append(2 * (2 + weight) * base_angle(gap_sum / 2)
                      - 2 * base_angle(gap_sum) - 180 + (90 * (marks - 1) - 64 * marks) * weight)
    return max(scores)


unmarked = 6 * base_angle(120) - 180
all_marked = unmarked + weight * (unmarked + 180 - 3 * 64)
print(f"32-site height {height:.15f}   squared loss {1-height**2:.15f}   weight {weight:.15f}")
print(f"31-site test height {target_height:.15f}   face limit {face_limit:.12f}")
for marks, score in enumerate([unmarked, mixed_maximum(1), mixed_maximum(2), all_marked]):
    assert face_limit - score > 0.00119
    print(f"marks {marks}   score {score:.12f}   clearance {face_limit-score:.12f}")

count_defect = 2 / 15 + 4 * weight / 5 - 2 * 0.0207
allowance = 116 * (height - target_height)
count_floor = 1 - (height - count_defect / 116)**2
print(f"Eriksson (9)   count defect {count_defect:.12f}   allowance {allowance:.12f}")
print(f"count-only squared loss floor {count_floor:.12f}")
assert count_defect + 2 / 4000 < allowance
assert 0.15098504 < count_floor < 0.15098506
assert abs(height**2 + 0.148805190622614 - 1) < 2e-15
assert abs(128 * acos(sqrt(1 - 0.5)) / pi - 32) < 1e-13
