"""Verify the rational upper-domain inequalities from replay.R."""
import csv,sys
from fractions import Fraction
from math import inf
def number(x):return inf if x=='Inf' else Fraction(x)
for hi,hc,nxt,nc in csv.reader(open(sys.argv[1]),delimiter='\t'):
 h=number(hi);n=number(nxt)
 assert h<n or (h==n and (hc=='FALSE' or nc=='TRUE')),(hi,hc,nxt,nc)
print('All certified interiors and closed right endpoints are consistent.')
