"""Shared raw-page selection for six outward arrays of normalized page charges."""

from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations
from math import ceil

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linprog, milp

from kv_cert_intervals import down, positive_sum_bounds
from replay_kv_coded_value_scan import VALUE_BUDGET
from replay_kv_page_value_residuals import raw_pages


BUDGET = float(down(VALUE_BUDGET))


def residual(charges, raw):
    return positive_sum_bounds(charges[:, ~raw])[1]


def improve(charges, raw):
    """First remove one raw page, then try opening one to close two."""
    raw = raw.copy()
    dropped = exchanged = 0
    while True:
        opened, coded = np.flatnonzero(raw), np.flatnonzero(~raw)
        base = charges[:, coded].sum(axis=1)
        # Approximate scores only order proposals. Retest each accepted change.
        order = np.argsort(np.max(base[:, None] + charges[:, opened], axis=0), kind="stable")
        for index in opened[order]:
            raw[index] = False
            if np.all(residual(charges, raw) <= BUDGET):
                dropped += 1
                break
            raw[index] = True
        else:
            for i, j in combinations(opened, 2):
                if not len(coded):
                    break
                estimate = (base + charges[:, i] + charges[:, j])[:, None] - charges[:, coded]
                k = coded[np.argmin(estimate.max(axis=0))]
                raw[[i, j, k]] = (False, False, True)
                if np.all(residual(charges, raw) <= BUDGET):
                    exchanged += 1
                    break
                raw[[i, j, k]] = (True, True, False)
            else:
                return raw, dropped, exchanged
            if not len(coded):
                return raw, dropped, exchanged
    # Every successful step decreases the number of raw pages by one.


@dataclass(frozen=True)
class Dyadic:
    """Represent all stored binary64 charges and the budget in common exact units."""

    head: list
    budget: int

    @classmethod
    def from_charges(cls, charges, budget=BUDGET):
        if (charges.ndim != 2 or not len(charges) or not np.isfinite(charges).all()
                or np.any(charges < 0.) or not np.isfinite(budget) or budget < 0.):
            raise ValueError("expected a nonnegative finite charge matrix and budget")
        head = [[float(c).as_integer_ratio() for c in row] for row in charges]
        b, bd = float(budget).as_integer_ratio()
        common = max(bd, max((d for row in head for _, d in row), default=1))
        return cls([[v * (common // d) for v, d in row] for row in head], b * (common // bd))

    def project(self, weights):
        if (len(weights) != len(self.head) or any(type(w) is not int or w < 0 for w in weights)
                or not any(weights)):
            raise ValueError("a head witness needs nonnegative integer weights with positive sum")
        return [sum(w * v for w, v in zip(weights, col, strict=True))
                for col in zip(*self.head, strict=True)], self.budget * sum(weights)

    def fractional_lower(self, weights):
        charges, budget = self.project(weights)
        need = sum(charges) - budget
        if need <= 0:
            return Fraction(0)
        for whole, value in enumerate(sorted(charges, reverse=True)):
            if need <= value:
                return whole + Fraction(need, value)
            need -= value
        raise ArithmeticError("opening every page must meet the projected budget")

    def cardinality(self, weights):
        return ceil(self.fractional_lower(weights))


def minimum_prefix(charges, priority):
    order = np.argsort(-priority, kind="stable")
    raw = np.zeros(len(order), dtype=bool)
    for i in order:
        if np.all(residual(charges, raw) <= BUDGET):
            break
        raw[i] = True
    return raw


def fixed_cardinality(exact, k, witnesses, order, node_limit):
    """Find a dyadic-feasible k-raw set or certify infeasibility by bounded DFS.

    For each witness and suffix, even its individually best remaining k pages
    cannot remove more than the k largest contributions in that suffix.
    A node may be pruned only with an exact integer inequality.
    """
    n = len(order)
    if not 0 <= k <= n:
        raise ValueError("raw count is outside the page set")
    rows, budgets, suffixes = [], [], []
    for weights in witnesses:
        source, limit = exact.project(weights)
        row = [source[p] for p in order]
        suffix = []
        for start in range(n + 1):
            remaining = sorted(row[start:], reverse=True)
            best = [sum(remaining)]
            for v in remaining[:k]:
                best.append(best[-1] - v)
            suffix.append(best)
        rows.append(row)
        budgets.append(limit)
        suffixes.append(suffix)
    visited = 0
    selected = []

    def visit(i, left, spent):
        nonlocal visited
        if visited >= node_limit:
            return "node_limit", None
        visited += 1
        if any(s + table[i][left] > b for s, table, b in zip(spent, suffixes, budgets, strict=True)):
            return "infeasible", None
        if left == 0 or n - i == left:
            # Unit witnesses checked every exact head constraint in this leaf.
            return "feasible", selected + (order[i:] if left else [])
        selected.append(order[i])
        status, choice = visit(i + 1, left - 1, spent)
        selected.pop()
        if status != "infeasible":
            return status, choice
        return visit(i + 1, left, [s + row[i] for s, row in zip(spent, rows, strict=True)])

    status, choice = visit(0, k, [0] * len(rows))
    return status, choice, visited


def search(charges, *, node_limit=100_000):
    exact = Dyadic.from_charges(charges)
    heads, pages = charges.shape
    unit = [[int(i == h) for i in range(heads)] for h in range(heads)]
    per_head = [exact.cardinality(w) for w in unit]
    greedy, _ = raw_pages(charges)
    picked, drops, exchanges = improve(charges, greedy)
    report = {
        "greedy": np.flatnonzero(greedy).tolist(), "local": np.flatnonzero(picked).tolist(),
        "drops": drops, "exchanges": exchanges, "head_lower": per_head,
        "lp_weight": [], "lp_raw_estimate": None, "weighted_lower": max(per_head),
        "milp_status": None, "milp_nodes": None, "branches": [],
    }
    best = picked.copy()
    witnesses = unit.copy()
    lower = max(per_head)
    if pages:
        # Coded variables y_j in [0,1], maximize sum y_j with C y <= b.
        scaled = charges / BUDGET
        lp = linprog(-np.ones(pages), A_ub=scaled, b_ub=np.ones(heads), bounds=(0., 1.), method="highs")
        if not lp.success:
            raise ArithmeticError(f"bounded page LP failed: {lp.message}")
        report["lp_raw_estimate"] = float(pages + lp.fun)
        dual = np.maximum(0., -lp.ineqlin.marginals)
        if dual.max() > 0.:
            weights = np.rint((dual / dual.max()) * 2**30).astype(np.int64).tolist()
            report["lp_weight"] = weights
            witnesses.append(weights)
            lower = max(lower, exact.cardinality(weights))
            report["weighted_lower"] = lower
        for priority in (1. - lp.x, dual @ scaled):
            candidate = minimum_prefix(charges, priority)
            if candidate.sum() < best.sum():
                best = candidate
        if lower < best.sum():
            result = milp(-np.ones(pages), integrality=np.ones(pages), bounds=Bounds(0., 1.),
                          constraints=LinearConstraint(scaled, -np.inf, np.ones(heads)),
                          options={"node_limit": node_limit, "mip_rel_gap": 0.})
            report["milp_status"] = int(result.status)
            report["milp_nodes"] = getattr(result, "mip_node_count", None)
            if result.x is not None:
                candidate = result.x < .5
                if candidate.sum() < best.sum() and np.all(residual(charges, candidate) <= BUDGET):
                    best = candidate

        while lower < int(best.sum()):
            # The MILP proposes masks. Only a witnessed bound or a complete
            # exact traversal can exclude a better cardinality.
            k = int(best.sum()) - 1
            # High-fraction raw pages first, then the projected head charge.
            order = np.lexsort((np.arange(pages), -(dual @ scaled), lp.x)).tolist()
            status, choice, visited = fixed_cardinality(exact, k, witnesses, order, node_limit)
            report["branches"].append({"raw_count": k, "outcome": status, "nodes": visited, "order": order})
            if status == "infeasible":
                lower = k + 1
            elif status == "feasible":
                candidate = np.zeros(pages, dtype=bool)
                candidate[choice] = True
                if np.any(residual(charges, candidate) > BUDGET):
                    report["branches"][-1]["outcome"] = "exact_only"
                    break
                best = candidate
            else:
                break
    if not lower <= best.sum() or not np.all(residual(charges, best) <= BUDGET):
        raise ArithmeticError("the certified lower and feasible upper cardinalities disagree")
    report.update(raw=np.flatnonzero(best).tolist(), lower=lower, optimal=bool(lower == best.sum()))
    return best, report
