"""Independent partial fractions for the same rational examples."""
from mpmath import mp as m
from fractions import Fraction as F
import json
from flint import ctx,arb
from certify import enclose

def val(text):
    a=F(text)
    return m.mpf(a.numerator)/a.denominator

def response(rec):
    data=[tuple(map(val,row)) for row in rec['reservoirs']]
    t=val(rec['time'])
    def secular(x):
        return 2+sum(p*r/(r-x) for p,r,l in data)
    poles=[r for p,r,l in data]+[m.mpf(6)]
    total=m.mpf(0)
    for a,b in zip(poles,poles[1:]):
        for _ in range(710):
            z=(a+b)/2
            if secular(z)<0:
                a=z
            else:
                b=z
        u=sum(p*l*r/(r-z) for p,r,l in data)
        v=sum(p*r/(r-z)**2 for p,r,l in data)
        total+=u/(z*v)*m.exp(-z*t)
    return total

m.dps=250
ctx.prec=640
worst=m.mpf(0)
cases=json.load(open('cases.json'))
for rec in cases:
    direct=response(rec)
    interval=enclose(rec)
    center=interval.mid()
    a,b=center.man_exp()
    ratio=abs(m.mpf(int(a))*m.mpf(2)**int(b)/direct-1)
    assert direct>0 and ratio<m.mpf('1e-70')
    worst=max(worst,ratio)
print('Partial fractions:',len(cases),'cases, max relative difference from ball midpoint',m.nstr(worst,5))
