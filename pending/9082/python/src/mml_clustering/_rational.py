"""Parse the same nonnegative rational endpoints as the native scanner.

The Decimal conversion avoids reliance on CPython's process-wide limit for
converting very long strings into integers. No global settings are changed.
"""
from decimal import Decimal
from fractions import Fraction
import re

_PATTERN=re.compile(r"([+-]?)(?:([0-9]+)/([0-9]+)|([0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE]([+-]?[0-9]+))?)")

def rational(x):
    if isinstance(x,Fraction):
        if x<0:raise ValueError("Resolutions must be nonnegative.")
        return x
    if not isinstance(x,str):
        raise ValueError("Supply a resolution string.")
    parsed=_PATTERN.fullmatch(x)
    if not parsed:raise ValueError("Invalid nonnegative resolution.")
    sign,a,b,m,e=parsed.groups()
    if a is not None:
        d=int(Decimal(b))
        if not d:raise ValueError("A resolution fraction must have a positive denominator.")
        value=Fraction(int(Decimal(a)),d)
    else:
        exponent=Decimal(e or "0")
        if not -10000<=exponent<=10000:
            raise ValueError("Resolution exponents must be between -10000 and 10000.")
        value=Fraction(Decimal(m+"e"+str(int(exponent))))
    if sign=="-" and value:raise ValueError("Resolutions must be nonnegative.")
    return value


def as_text(q):
    if q.denominator==1:return str(Decimal(q.numerator))
    return str(Decimal(q.numerator))+"/"+str(Decimal(q.denominator))


def exact_score(x):
    """A classical modularity may be negative even though r cannot be."""
    return -rational(x[1:]) if x.startswith("-") else rational(x)
