#!/usr/bin/env python3
"""Exhaustive exact checks for consecutive-pair bases of the binomial LP.

Run python3 verify_bases.py. It writes three CSV files beside the script.
A cut is represented by 0, inf, or integer coefficients in increasing
powers of r=p/(1-p), with the unique positive root denoting the cut.

No transition rule or spread formula is used to find the active bases.
All enumeration and all checks use integer or rational arithmetic.
"""
import csv
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from math import comb, gcd, isqrt, prod
from pathlib import Path

HERE = Path(__file__).resolve().parent
LIMITS = {2: 60, 4: 100, 6: 40, 8: 28, 10: 24, 12: 22}
ZERO, INFINITY = (0,), (1,)


def require(ok, details):
    if not ok:
        raise ArithmeticError(details)


def primitive(a):
    """Primitive part of a low-coefficient-first polynomial, leading sign +."""
    while a and not a[-1]:
        a.pop()
    if not a:
        return ()
    g = gcd(*a)
    if a[-1] < 0:
        g = -g
    return tuple(c // g for c in a)


def polynomial_gcd(f, g):
    """Euclid over Q, using integer pseudo-remainders."""
    while g:
        if len(g) == 1:
            return (1,)
        a = list(f)
        while len(a) >= len(g):
            leading = a[-1]
            shift = len(a) - len(g)
            a = [v * g[-1] for v in a]
            for i, c in enumerate(g):
                a[shift + i] -= leading * c
            while a and not a[-1]:
                a.pop()
        f, g = g, primitive(a)
    return f


def sign_at(f, num, den):
    """Sign of den**deg(f) * f(num/den), den positive."""
    value, scale = f[-1], 1
    for c in reversed(f[:-1]):
        scale *= den
        value = value * num + c * scale
    return (value > 0) - (value < 0)


@lru_cache(maxsize=16384)
def compare(f, g):
    """Order the two positive roots. Return -1, 0, 1.

    A nontrivial cut polynomial is negative below its simple positive root
    and positive above. Bisect at odds j/(2**depth-j), i.e. at dyadic p.
    A GCD with opposite constant and leading signs certifies a shared root,
    because each input has just one positive root, of multiplicity one.
    """
    if f == g:
        return 0
    if f == ZERO or g == INFINITY:
        return -1
    if f == INFINITY or g == ZERO:
        return 1
    j, scale = 1, 2
    while True:
        a, b = sign_at(f, j, scale - j), sign_at(g, j, scale - j)
        if a != b:
            return -1 if a > b else 1
        if not a:
            return 0
        if scale == 4096 and polynomial_gcd(f, g)[0] < 0:
            return 0
        j = 2 * j - a
        scale *= 2


def cut_text(f):
    if f == ZERO:
        return "0"
    if f == INFINITY:
        return "inf"
    return " ".join(map(str, f))


def reflect(f):
    if f == ZERO:
        return INFINITY
    if f == INFINITY:
        return ZERO
    return tuple(-c for c in reversed(f))


def paired_starts(n, k):
    d = k // 2
    for compressed in combinations(range(n - d), d):
        yield tuple(x + j for j, x in enumerate(compressed))


def enumerate_active(n, k):
    """Basic weights are E[L_y(X)] for X~Bin(n,p), L_y cardinal on A U {n}.

    The numerator in odds is sum_x binom(n,x) r^x L_y(x). Its coefficients
    have at most one sign change. Indeed, the product over all pairs is
    nonnegative off the nodes, the remaining n factor is negative, and the
    omitted y factor changes sign across y. At y itself L_y(y)=1.
    The weight at n is strictly positive in the interior.

    Multiplication by (1+r)^(-n) gives a polynomial in p of degree <=k,
    since each L_y has degree k. Thus (1+r)^(n-k) divides the numerator.
    For y<n the quotient has degree <=k-1 since L_y(n)=0. Recover it by
    exact series division from the first k coefficients. Descartes' rule
    is applied to the ORIGINAL numerator, so a change of endpoint signs
    isolates exactly one simple positive root even after division.
    """
    binoms = tuple(comb(n, x) for x in range(k))
    inv = [(-1)**j * comb(n - k + j - 1, j) for j in range(k)]
    division = [inv[j::-1] for j in range(k)]
    active = []
    singleton = 0
    total = 0
    for starts in paired_starts(n, k):
        total += 1
        nodes = tuple(y for a in starts for y in (a, a + 1)) + (n,)
        terms = [binoms[x] * prod(x - z for z in nodes) for x in range(k)]
        left, right = ZERO, INFINITY
        # Testing the extreme pairs first merely speeds up infeasibility checks.
        order = (starts[0],) if k == 2 else (starts[0], starts[-1]) + starts[1:-1]
        for a in order:
            for y in (a, a + 1):
                # On the original basis including n, the lower node has
                # positive Lagrange denominator and the upper one negative.
                s = 1 if y == a else -1
                raw = [s * v // (x-y) if x != y else
                       binoms[x] * prod(abs(y-z) for z in nodes if z != y)
                       for x, v in enumerate(terms)]
                coeff = [sum(v*c for v, c in zip(raw, row)) for row in division]
                while coeff and not coeff[-1]:
                    coeff.pop()
                require(coeff, (n, k, starts, y, "zero polynomial"))
                first = next(i for i, c in enumerate(coeff) if c)
                lo, hi = coeff[first], coeff[-1]
                if lo > 0 and hi > 0:
                    continue
                require(lo * hi < 0, (n, k, starts, y, "unexpected signs"))
                f = primitive(coeff[first:])
                if lo < 0:
                    if compare(left, f) < 0:
                        left = f
                elif compare(right, f) > 0:
                    right = f
            if compare(left, right) > 0:
                break
        relation = compare(left, right)
        if relation < 0:
            active.append((starts, left, right))
        elif relation == 0:
            singleton += 1
    require(total == comb(n - k // 2, k // 2), (n, k, "basis count"))
    return total, singleton, active


def node_text(nodes):
    return " ".join(map(str, nodes))


def check(n, k, writer, exceptional):
    total, singleton, active = enumerate_active(n, k)
    require(active and active[0][1] == ZERO and active[-1][2] == INFINITY,
            (n, k, "endpoints"))
    count = len(active)
    changes = []
    spreads = []
    for i, (starts, left, right) in enumerate(active):
        spread = starts[-1] + 1 - starts[0]
        spreads.append(spread)
        writer.writerow((n, k, i+1, node_text(starts), spread,
                         cut_text(left), cut_text(right)))
        opposite, lower, upper = active[-1-i]
        require(tuple(n-2-x for x in reversed(starts)) == opposite and
                compare(reflect(left), upper) == 0 and
                compare(reflect(right), lower) == 0,
                (n, k, starts, "reflection"))
        if i == 0:
            continue
        prev, _, prev_right = active[i-1]
        require(compare(prev_right, left) == 0,
                (n, k, prev, starts, "gap, overlap or lexicographic disorder"))
        require(all(y-x in (0, 1) for x, y in zip(prev, starts)),
                (n, k, prev, starts, "nonunit shift"))
        old = {z for a in prev for z in (a, a+1)}
        new = {z for a in starts for z in (a, a+1)}
        leaving = {x for x, y in zip(prev, starts) if x != y}
        entering = {x+2 for x in leaving}
        require(leaving and leaving == old-new and entering == new-old,
                (n, k, prev, starts, "colliding shift"))
        changes.append(len(leaving))
        if len(leaving) > 1:
            common = polynomial_gcd(prev_right, left)
            require(common[0] < 0, (n, k, "invalid common cut"))
            # Repeated cuts are often rational. Report a fraction only
            # when the primitive polynomial itself is linear, or when
            # exact substitution certifies a root at a small denominator.
            p = None
            if len(common) == 2:
                p = Fraction(-common[0], common[1] - common[0])
            else:
                for den in range(2, n+2):
                    for num in range(1, den):
                        if not sign_at(common, num, den-num):
                            p = Fraction(num, den)
                            break
                    if p is not None:
                        break
            exceptional.writerow((n, k, i, node_text(prev), node_text(starts),
                                  node_text(sorted(leaving)), node_text(sorted(entering)),
                                  len(leaving), p or "", cut_text(common)))
    require(sum(changes) == (k//2)*(n-k), (n, k, "shift count"))
    expected = isqrt(n-2)+2 if k == 4 else ""
    if expected:
        require(max(spreads) == expected, (n, k, max(spreads), expected))
    if k == 2:
        require(max(spreads) == 1, (n, k, "single pair"))
    return (n, k, total, count, singleton, total-count-singleton, count-1,
            changes.count(1), sum(x > 1 for x in changes), max(changes, default=0),
            min(spreads), max(spreads), expected)


def main():
    with (HERE / "basis_summary.csv").open("w", newline="", encoding="utf-8") as s, \
         (HERE / "active_bases.csv").open("w", newline="", encoding="utf-8") as a, \
         (HERE / "exceptional_bases.csv").open("w", newline="", encoding="utf-8") as e:
        summary, active, exceptional = (csv.writer(f, lineterminator="\n") for f in (s, a, e))
        summary.writerow(("n", "k", "enumerated", "active", "isolated_interior",
                          "empty_interior", "transitions", "one_pair_shifts",
                          "simultaneous_shifts", "max_pairs_shifted", "min_spread",
                          "max_spread", "predicted_k4_spread"))
        active.writerow(("n", "k", "index", "pair_starts", "spread",
                         "left_odds_polynomial", "right_odds_polynomial"))
        exceptional.writerow(("n", "k", "from_index", "old_pair_starts", "new_pair_starts",
                              "leaving", "entering", "multiplicity", "certified_p",
                              "common_odds_polynomial"))
        for k, last in LIMITS.items():
            previous = 0
            totals = [0] * 4
            for n in range(k+2, last+1):
                row = check(n, k, active, exceptional)
                require(row[11] >= previous, (n, k, previous, row[11], "spread decrease"))
                previous = row[11]
                summary.writerow(row)
                for j, idx in enumerate((2, 3, 6, 8)):
                    totals[j] += row[idx]
                compare.cache_clear()
            print(f"k={k}, n={k+2}..{last}, bases={totals[0]}, active={totals[1]}, "
                  f"transitions={totals[2]}, simultaneous={totals[3]}", flush=True)
    print("All exact checks passed.")


if __name__ == "__main__":
    main()
