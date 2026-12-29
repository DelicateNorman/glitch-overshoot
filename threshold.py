"""Threshold identities, moment parametrizations and limits."""
import sympy as s
u,v,z,y,h,p,a,b,L,x=s.symbols('u v z y h p a b L x')
r1=2-u
r2=2+v/u
w=v/(u**2+v)
D=2+w*r1/(r1-z)+(1-w)*r2/(r2-z)
N=(w-s.Rational(1,5))*r1/(r1-z)+(1-w)*r2/(r2-z)
def zero(expr):
    assert s.cancel(expr)==0
zero(N-D+2-r1/(5*(z-r1)))
zero(D.subs(z,s.Rational(11,10)*r1)-2*(11*u**2+8*u-40*v)/(10*v+11*u**2-2*u))
zero(w*r1+(1-w)*r2-2)
zero(w*u*u+(1-w)*(r2-2)**2-v)
j=(2-5*v)/3
hi=(v-j)/(2*(1-j))
mid=s.Rational(4,5)-hi
zero(-s.Rational(1,5)+j*mid+hi)
zero(s.Rational(1,5)+j*j*mid+hi-v)
p=(v-4*x*x)/(5*v+1-8*x-4*x*x)
a=s.Rational(1,5)-p
b=s.Rational(4,5)
d=(p-b*x)/a
zero(-p+a*d+b*x)
zero(p+a*d*d+b*x*x-v)
J=-s.Rational(4,15)*y**3+h*y*y/5+(1-h*h)*y/10
zero(J-(y/10-y**3/6-y*(h-y)**2/10))
zero(J.subs(h,y).subs(y,1/s.sqrt(5))-1/(15*s.sqrt(5)))
zero(J.subs(h,0).subs(y,1/s.sqrt(8))-1/(30*s.sqrt(2)))
zero(J.subs(h,1).subs(y,s.Rational(1,2))-s.Rational(1,60))
print('Two-rate threshold, moment identities and all three peak coefficients passed.')
for vv in [s.Rational(3,8),s.Rational(19,40),s.Rational(1,2)]:
    q=D.subs({u:1,v:vv,z:s.Rational(11,10)})
    print('Variance',vv,'endpoint test value',q)
    assert s.sign(q)==s.sign(19-40*vv)
