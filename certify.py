"""Exact moments and enclosing Poisson series. Input uses rational strings."""
from fractions import Fraction as F
from flint import arb as A,ctx
from copy import deepcopy
import json,sys

def need(ok):
    if not ok:raise ValueError('invalid input or certificate failed')
def ball(r):
    return A(r.numerator)/r.denominator
def read(rec):
    s,t=map(F,(rec['sigma'],rec['time']))
    need(0<s<1 and 0<t)
    triples=[tuple(map(F,a)) for a in rec['reservoirs']]
    need(all(p>0 and 1<=r<=3 and 0<=l<=1 for p,r,l in triples))
    need(sum(p for p,r,l in triples)==1)
    need(sum(p*l for p,r,l in triples)==F(4,5))
    need(sum(p*r for p,r,l in triples)==2)
    need(sum(p*(r-2)**2 for p,r,l in triples)==s*s)
    return s,t,triples

def enclose(rec):
    s,t,data=read(rec)
    rows=[(ball(p),ball(r),ball(l)) for p,r,l in data]
    x=A(0)
    w=[l for p,r,l in rows]
    arg=3*ball(t)
    term=(-arg).exp()
    lower=A(0)
    cutoff=ctx.prec+int(6*t)
    for j in range(cutoff+1):
        lower+=term*x
        term*=arg/(j+1)
        x,w=(2*x/3+sum(p*r*h/6 for (p,r,l),h in zip(rows,w)),
             [(1-r/3)*h+(r/3)*x for (p,r,l),h in zip(rows,w)])
    tail=term/(1-arg/(cutoff+2))
    need(tail>0)
    observed=lower.union(lower+tail)
    return observed-4*A(1)/15

def test(rec):
    val=enclose(rec)
    need(val>0)
    return val

def negative(rec):
    for path,v in [(('sigma',),'0'),(('sigma',),'1/2'),(('time',),'-1'),(('time',),'1/1000'),
                   (('reservoirs',0,0),'0'),(('reservoirs',0,1),'2'),(('reservoirs',0,1),'4'),
                   (('reservoirs',0,2),'1/10'),(('reservoirs',1,2),'-1')]:
        r=deepcopy(rec)
        d=r
        for key in path[:-1]:
            d=d[key]
        d[path[-1]]=v
        try:test(r)
        except ValueError:continue
        raise ArithmeticError('Damaged record accepted')
    print('Rejected nine invalid or nonpositive examples.')

if __name__=='__main__':
    ctx.prec=640
    cases=json.load(open(sys.argv[1] if len(sys.argv)>1 else 'cases.json'))
    for j,row in enumerate(cases):
        s,t,data=read(row)
        v=test(row)
        print(j+1,len(data),'rates, excess / sigma^3',(v/ball(s)**3).str(14),flush=True)
    if len(sys.argv)==1:
        negative(cases[0])
