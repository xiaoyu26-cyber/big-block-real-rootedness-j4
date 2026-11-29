"""Rigorous 1D envelopes on the tilted saddle chart. mpmath 1.3."""
from arithmetic import iv, min_bound as min, max_bound as max
iv.dps=35
I=iv.mpf
pi=iv.pi
abase=I(12)
a=abase
P=1/(a+1)
# Uniform lower T and upper T/a, from H/(S(a+c)-H exp(-a)).
H=I('1.5')+2/a+1/a**2
assert H*a*iv.exp(-a)<I('.002')
assert H/(iv.sin(I('1.5'))/I('1.5')-I('.002'))<3

def s(y):
    return iv.sin(y)/y if y>0 else I(1)
def check(j,hmax):
    l,b=I(j)/100,I(j+1)/100
    a=abase
    for _ in range(3):
        P=1/(a+1)
        activation=3*(pi+iv.atan2(3*(s(b)-P),b)/2)/(1+P+2*(1+(b/a)**2)/a)
        upper=(I('1.5')+2/a+1/a**2)/(s(b)-I('.002'))
        a=max(a,(activation/(upper*b**3)).a)
    P=1/(a+1)
    T0=(3*a/2-I('.5'))/s(l)
    S=s(b)
    g=S-P
    z3=(1+(b/a)**2)/(a*(1-hmax/a)**3)
    z4=(1+(b/a)**2)/(a*a*(1-hmax/a)**4)
    assert iv.exp(hmax)*z4<1/(2*pi**2)
    # Activation, by the divided difference on the vertical interval.
    U=max((3*(pi+iv.atan2(3*(s(b)-P),b)/2)/(1+P+2*(1+(b/a)**2)/a)).a,(T0*l**3).a)
    hratio=min(I(1),hmax/b).a
    Hratio=min(I(1),hmax/l).b if l>0 else I(1)
    hh=min(b,hmax).b
    V=(U*hratio**2).a
    # Bounds for third derivatives on the two half cores.
    root2=iv.sqrt(2)
    A=(iv.exp(hh)+P+2*z3)*root2/3
    B=(iv.exp(hh)+6*z4)/6
    # Lower real bound on left; upper real bound on right.
    left=(2*iv.exp(hh)+4*root2*z3)/6
    yr=b+hh
    # sin y - cos y is increasing here; right exponential <=1.
    right=(2*max(I(0), (iv.sin(yr)-iv.cos(yr)).b)+2*P+4*root2*z3)/6
    L=g-left*Hratio; R=g-right*Hratio
    assert L>0 and R>0
    norm=iv.sqrt((1+2/a)**2+(b/3)**2)
    M=iv.sqrt(norm/pi); Mv=M/root2
    # Integrate actual damping by slabs in scaled u, with analytic Gaussian tail.
    # Finer |delta|/b <= u/sqrt(U) near the center.
    core=I(0)
    for gamma,slope in ((L,left),(R,right)):
        for i in range(120):
            lo,hi=I(i)/12,I(i+1)/12
            curv=g-slope*min(Hratio,(hi/iv.sqrt(U)).b)
            core+=(B*b*hi**4+(min(A,((1+P+2*(1+(b/a)**2)/a)*root2/3+B*min(hh,(b*hi/iv.sqrt(U)).b)).b))**2/2*hi**6)*iv.exp(-curv*lo**2)/12
        # moments beyond 10; split the exponent in half.
        core+=iv.exp(-gamma*50)*iv.sqrt(pi)*(B*b*3/(8*(gamma/2)**I('2.5'))+A**2/2*15/(16*(gamma/2)**I('3.5')))
    core*=M/U
    gauss=M*iv.exp(-g*V)/(g*iv.sqrt(V))
    alpha=S-P;beta=(1-hh/2)*S-P
    lower=I(0) if b<=hmax else Mv*iv.sqrt(2/(alpha*hratio))*iv.exp(-L*V)
    if b>hmax:
        # sqrt(u) exp(-L*r^2*u) decreases beyond U_min in this case.
        if 2*L*V>1:
            lower=min(lower,(Mv*(1-hratio)*iv.sqrt(U)*iv.exp(-L*V)).b)
    pifac=Mv*iv.sqrt(3*b/a)/pi
    upper=Mv/(beta*iv.sqrt(V))*iv.exp(-R*V)+pifac*iv.exp(-R*V)
    arc=4*(a+1)*Mv*iv.sqrt(3*a*b)*iv.exp(-(1+a-hh)*(a-hh+I("1.25")-pi**2)/2)
    assert 1-hh+a>=a and a-hh+I("1.25")>pi**2
    return (core+gauss+lower+upper+arc).b
if __name__=='__main__':
    worst=0
    for j in range(150):
        x=check(j,I(".36"))
        if float(x)>worst:
            worst=float(x); at=j
        assert x<I('.927417'),(j,x)
    print('a>=12, b in (0,1.50], 150 boxes; maximum upper endpoint',worst,'at',at,'/100')
