from fractions import Fraction
import csv
from pathlib import Path

def rows(name):
    with Path(__file__).with_name(name).open(encoding="utf-8-sig") as fh:
        return list(csv.DictReader(fh,delimiter="\t"))

intervals = [(Fraction(s["lower"]), None if s["upper"]=="Inf" else Fraction(s["upper"]),
              s["lower_closed"]=="TRUE",s["upper_closed"]=="TRUE",s["partition"])
             for s in rows("endpoint_lookup.tsv")]
for row in rows("probe.tsv"):
    point = Fraction(row["r"])
    owners = [label for l,u,lc,uc,label in intervals
              if (l<point or (lc and l==point)) and (u is None or u>point or (uc and u==point))]
    assert len(owners)==1
    print(owners[0])
