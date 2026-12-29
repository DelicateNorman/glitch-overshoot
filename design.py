"""Generate rational examples in the small-spread and large-spread regimes."""
import json
from fractions import Fraction as F
from mpmath import mp
mp.dps=90

def rational(x,bits=45):
    p=10**bits
    return F(int(x*p),p)
def triple(s):
    v=s*s
    x=s*rational(1/(2*mp.sqrt(5)))
    p=(v-4*x*x)/(5*v+1-8*x-4*x*x)
    y=(5*p-4*x)/(1-5*p)
    return [(p,1,0),(F(1,5)-p,2+y,0),(F(4,5),2+x,1)]
def double(s):
    v=s*s
    return [(v/(1+v),1,0),(1/(1+v),2+v,F(4,5)*(1+v))]
def wide(s):
    j=(2-5*s*s)/3
    p=(s*s-j)/(2*(1-j))
    return [(F(1,5),1,0),(F(4,5)-p,2+j,1),(p,3,1)]

def record(s,t,points):
    return dict(sigma=str(s),time=str(t),reservoirs=[[str(x) for x in p] for p in points])
cases=[]
for j in [2,4,8,16,24,32]:
    s=F(1,10**j)
    for k,model in [(5,triple),(8,double)]:
        t=rational(mp.log(mp.sqrt(k)*10**j))
        cases.append(record(s,t,model(s)))
for i,t in [(7,2),(8,2),(9,3)]:
    s=F(i,10)
    cases.append(record(s,t,wide(s)))
with open('cases.json','w') as stream:
    json.dump(cases,stream,indent=2)
    stream.write('\n')
