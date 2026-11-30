"""Generate exact projection fixtures from IEEE binary64 inputs with Python's Fraction.

Run this script with the path for its JSON output. The R checker runs the public
Seurat entry point on the same inputs and compares the selected table and codes.
"""
from fractions import Fraction
from functools import lru_cache
from math import gcd, lcm, nextafter, inf
import argparse
import json
import random
import sys


@lru_cache(maxsize=256)
def table(k):
    return tuple(Fraction(t, 2 * k - t) for t in range(1, k + 1))


def nearest(x, k):
    if k <= 128:
        # Exhaustive exact comparison, ascending order gives the smaller tied code.
        errors = [abs(x - y) for y in table(k)]
        best = min(errors)
        return errors.index(best) + 1, best
    # Higher k is only used with a supplied dictionary or an exactly recognized one.
    # Compare the two grid entries bordering x by independent exact binary search.
    low, high = 1, k
    while low < high:
        mid = (low + high) // 2
        if Fraction(mid, 2 * k - mid) < x:
            low = mid + 1
        else:
            high = mid
    opts = [(abs(x - Fraction(t, 2 * k - t)), t) for t in {low, max(1, low - 1)}]
    error, code = min(opts)
    return code, error


def canonical_dictionary(raw):
    # Match the correctly rounded wire representation of each table entry. At this
    # bounded k the inverse identifies a unique candidate t. Confirm by rounding
    # the rational t/(2k-t) once; the rounded inverse is only a candidate generator.
    for k in range(1, 65537):
        for x in raw:
            t = round((2 * k * x) / (1 + x))
            if not (1 <= t <= k and t / (2 * k - t) == x):
                break
        else:
            return k
    return None


def exact_dictionary(normalized):
    # For x=a/b (in lowest terms), t=2ka/(a+b) must be integral.
    k = 1
    for x in normalized:
        denom = x.numerator + x.denominator
        k = lcm(k, denom // gcd(denom, 2 * x.numerator))
    return k if k <= 65536 else None


def fixture(name, raw, supplied=None):
    raw = list(map(float, raw))
    scale = max([1.0, *raw])
    normalized = [Fraction(x) / Fraction(scale) for x in raw]
    if supplied is None:
        k = canonical_dictionary(raw) if scale == 1.0 else exact_dictionary(normalized)
        selection = "exact_match"
        if k is None:
            k = min(range(1, 129), key=lambda size: max(nearest(x, size)[1] for x in normalized))
            selection = "minimax"
    else:
        k = min(supplied, 65536)
        selection = "supplied"
    codes = [nearest(x, k)[0] for x in normalized]
    return dict(name=name, raw_hex=[x.hex() for x in raw], supplied=supplied,
                k=k, selection=selection, codes=codes)


def cases():
    yield fixture("reported-normalized-tie", [7, 15], 4)
    yield fixture("reported-minimax", [0.003937068898705727, 1-2**-53])
    yield fixture("minimax-exact-tie", [1/2, 1-2**-53])
    yield fixture("preserve-canonical-double", [0.1, 1.0])
    yield fixture("common-grid-beyond-small-cap", [1/513, 0.5])
    yield fixture("incompatible-grid", [1/513, 1/525])
    yield fixture("scaled-dictionary", [3, 7, 9, 15])
    yield fixture("scaled-k-exact-cap", [1, 131071])
    yield fixture("canonical-exact-cap", [1/131071])
    yield fixture("requested-k-clamped", [1/131071, 0.125, 1.0], 65537)
    yield fixture("one-entry-table", [2**-1074, 7, 15], 1)
    yield fixture("extreme-magnitude", [2**-1074, sys.float_info.max])
    yield fixture("scaled-subnormal-neighbors", [2**-1074, 2**-1073, sys.float_info.max], 65536)
    yield fixture("normalized-midpoint-and-neighbors", [nextafter(7, 0), 7, nextafter(7, inf), 15], 4)
    yield fixture("scale-rounds-to-canonical", [1, nextafter(3.0, inf), 3.0])
    for k, s in ((2, 1), (3, 2), (7, 2), (127, 85), (65536, 65534)):
        midpoint = float((Fraction(s, 2*k - s) + Fraction(s + 1, 2*k - s - 1)) / 2)
        yield fixture(f"near-midpoint-k{k}", [nextafter(midpoint, 0), midpoint, nextafter(midpoint, inf)], k)
    rng = random.Random(20704)
    for idx in range(14):
        scale = [1, 7, 255, 2**-900, sys.float_info.max][idx % 5]
        raw = [scale * rng.random() for _ in range(4)] + [scale]
        yield fixture(f"random-{idx:02}", raw, None if idx % 3 else rng.choice((3, 17, 65536)))
    # 257 distinct positive edge classes force the large-set interval search
    # for every candidate minimax k. These interior values are exact entries
    # of no single allowed dictionary; use the complete Fraction oracle.
    raw = [37 * (i + rng.random()) / 258 for i in range(257)] + [37]
    yield fixture("many-distinct-weights", raw)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output")
    args = parser.parse_args()
    with open(args.output, "w", encoding="utf-8") as dest:
        json.dump(list(cases()), dest, indent=2)
        dest.write("\n")
