'''Uniform in a>=A and b in each rational box, not sampling individual saddles.
Proof in companion manuscript. mpmath interval operations, exact rational input.
'''
from arithmetic import iv, min_bound as min, max_bound as max
from fractions import Fraction as F
from pathlib import Path
import csv
iv.dps=35
I=iv.mpf

def R(x):
    x=F(x);return I(x.numerator)/x.denominator

def D(x):return (iv.sin(x)-x*iv.cos(x))/(2*x**3)
def S(x):return iv.sin(x)/x

def bound(A,lo,hi,h,parts=128):
    A,l,b,h=map(R,(A,lo,hi,h))
    assert (b+h).b<iv.pi.a and h.b<l.a
    Sm=S(l).b; sm=S(b).a # sinc monotone
    T0=((3*A/2-I(1)/2)/Sm).a
    corr=(Sm*(1+b*b/A**2)/A**2).b
    Db=D(b).a; Dpi=(1/(2*iv.pi**2)).a
    assert Db>corr and Dpi>corr
    M=iv.sqrt((1+(iv.sqrt(1+(b/(A+1))**2)+1)*Sm)/(2*iv.pi)).b
    c3=((1+Sm/(A+1)+2*Sm*(1+b*b/A**2)/A)/6).b
    c4=((1+6*Sm*(1+b*b/A**2)/A**2)/24).b
    gg=(l*l*(Db-corr)).a
    gl=gg/4;gr=(l*l*(Dpi-corr)).a
    H=h*iv.sqrt(T0)
    core=I(0)
    for i in range(parts):
        x=h*i/parts;y=h*(i+1)/parts
        L=((2*l-y)**2*(Db-corr)/4).a
        RR=(l*l*(D(b+y).a-corr)).a
        assert L>0 and RR>0
        u0=iv.sqrt(T0)*x;u1=iv.sqrt(T0)*y
        W=c4*u1**4+c3**2*u1**6/2
        core+=H/parts*W*(iv.exp(-min(L,gg)*u0**2)+iv.exp(-min(RR,gg)*u0**2))
    core=M/T0*core
    def tail(g):return iv.exp(-g*H*H)/(2*g*H)
    tail0=M*(tail(gl)+tail(gr)+2*tail(gg))
    g=(gr*(iv.pi-b)**2).a
    # sqrt T exp(-gT) decreasing beyond 1/(2g).
    assert (g*T0).a>I(1)/2
    far=M*iv.sqrt(T0)*iv.exp(-g*T0)/((A+1)*iv.pi)
    g=(I(7)/16*(A-I(35)/4)*sm).a
    assert (g*T0).a>I(3)/2
    arc=M*iv.pi*Sm*T0**(I(3)/2)*iv.exp(-g*T0)
    return (core,tail0,far,arc), None
if __name__=='__main__':
    for k in range(180,280):
        lo,hi=F(k,100),F(k+1,100)
        vals,_=bound(10,lo,hi,min(F(9,10),F(313,100)-hi))
        assert sum(vals).b<R(F(384,1000))
    print('PASS 100 vertical chord boxes, error < .384')
