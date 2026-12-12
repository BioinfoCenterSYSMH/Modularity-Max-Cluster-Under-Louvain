from fractions import Fraction
import sys,csv
with open(sys.argv[1],encoding="utf-8-sig") as f:
    segments=list(csv.DictReader(f,delimiter="\t"))
for num in range(1,51):
    r=Fraction(num,10)
    hits=[]
    for x in segments:
        l,h=Fraction(x['lower']),Fraction(x['upper'])
        if (l<r or (l==r and x["lower_closed"]=="TRUE")) and (r<h or (r==h and x["upper_closed"]=="TRUE")):
            hits.append((x["partition"],"boundary" if r in (l,h) else "interior"))
    assert len(hits)==1
    print(*hits[0])
