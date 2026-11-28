"""Independent probes for all possible RB score comparisons on a tiny support graph."""
import csv
import sys
from fractions import Fraction as F
from itertools import combinations


def partitions(n):
    result = [()]
    for _ in range(n):
        result = [labels + (i,) for labels in result for i in range(max(labels, default=-1)+2)]
    return result


def potential_roots(n, arcs):
    """Cross every pair of partition score lines, also offset by the move tolerance."""
    lines = set()
    for membership in partitions(n):
        inside = 0
        in_degree = [0]*n
        out_degree = [0]*n
        for a, b in arcs:
            c, d = membership[a-1], membership[b-1]
            out_degree[c] += 1
            in_degree[d] += 1
            inside += c == d
        lines.add((inside, sum(a*b for a, b in zip(out_degree, in_degree))))
    tol = F(5, 2**51)
    roots = {F(0)}
    for (a, b), (c, d) in combinations(lines, 2):
        if b != d:
            for offset in (0, -tol, tol):
                x = F(len(arcs), b-d) * (a-c+offset)
                if x > 0:
                    roots.add(x)
    return roots


if __name__ == "__main__":
    n, infile, outfile = int(sys.argv[1]), sys.argv[2], sys.argv[3]
    with open(infile, newline="") as stream:
        arcs = [tuple(map(int, row)) for row in csv.reader(stream, delimiter="\t")]
    fixed = set(map(F, ("1/10", "1/3", "1/2", "4/5", "1", "7/6", "4/3", "3/2",
                        "2", "7/3", "3", "8", "15/16", "41/19", "89/41")))
    roots = potential_roots(n, arcs) if n <= 5 else {F(0)}
    points = sorted(roots | fixed)
    probes = sorted(set(points + [(a+b)/2 for a, b in zip(points,points[1:])] + [points[-1]+1]))
    with open(outfile, "w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(("p", "q", "native", "double", "double_p", "double_q"))
        for x in probes:
            y = float(x)
            writer.writerow((x.numerator, x.denominator, int(x>0), repr(y), *y.as_integer_ratio()))
