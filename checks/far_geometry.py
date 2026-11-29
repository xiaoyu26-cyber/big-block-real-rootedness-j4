"""Exact rational majorants for the far vertical chord (Python 3.9+)."""
from fractions import Fraction as Q
from math import factorial, isqrt

def q(s):
    return Q(str(s))
pi_lo,pi_hi=Q(314159,100000),Q(22,7)

def sqrt_lo(x):
    x=Q(x)
    return Q(isqrt((x.numerator*10**24)//x.denominator),10**12)

def sqrt_hi(x):
    return sqrt_lo(x)+Q(1,10**12)

def em(x):
    """Upper bound on exp(-x), x>=0."""
    x=Q(x)
    assert x>=0
    return 1/sum(x**k/factorial(k) for k in range(61))

def ep_small(x):
    x=Q(x)
    assert 0<=x<=1
    return sum(x**i/factorial(i) for i in range(10))+x**10/factorial(10)/(1-x/11)

def trig(x, sine):
    x=Q(x)
    # Taylor polynomial through degree 22; Lagrange remainder at most x^23/23!
    p=sum((-1)**k*x**(2*k+sine)/factorial(2*k+sine) for k in range(12) if 2*k+sine<=22)
    e=x**23/factorial(23)
    return p-e,p+e

def main():
    def atan_pair(x):
        lo=sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(10))
        return lo,lo+x**21/21
    l5,r5=atan_pair(Q(1,5)); l239,r239=atan_pair(Q(1,239))
    assert pi_lo<16*l5-4*r239 and 16*r5-4*l239<pi_hi  # Machin identity
    # Alternative far chord, no separate T assumption.
    assert trig(q('2.8'),1)[1]/q('2.8')<Q(1,8)
    assert trig(q('2.8'),0)[1]<q('-.9')
    assert trig(q('2.92'),1)[0]>0 and q('2.92')*trig(q('2.92'),0)[1]<-12*trig(q('2.92'),1)[1]
    assert trig(q('2.4'),0)[1]<q('-.7') and trig(pi_hi+q('.4'),0)[1]<q('-.7')
    assert q('2.92')+q('.4')<q('3.35') and pi_hi+q('.4')<q('3.6')
    assert q('3.35')**2<q('11.25') and q('3.6')**2<q('13.25')
    assert (q('3.35')**2-10)/2*100/(100+q('3.6')**2)>q('.53')
    assert (1+Q(1,11)+2*Q(110,1000))/6<Q(1,4)
    assert (1+6*Q(110,10000))/24<Q(1,20)
    # |Q|/T <= 1 + sqrt(1+(pi/11)^2) + 1 < 2pi.
    assert 2+sqrt_hi(1+(pi_hi/11)**2)<2*pi_lo
    g=q('.35'); T=Q(116); D=q('14.5'); h=q('.4')
    core=sqrt_hi(pi_hi)*(3/(80*g**2*sqrt_lo(g))+15/(256*g**3*sqrt_lo(g)))/T
    real=q('3.6')*sqrt_hi(T)*em(g*T*h*h)
    gauss=em(g*T*h*h)/(g*h*sqrt_lo(T))
    arc=4*D**2*em(q('.53')*D)
    assert q('.53')*D>2 and g*T*h*h>Q(1,2)
    assert pi_hi*q('1.1')<4 and q('1.1')**2*q('.9')>1
    assert core+real+gauss+arc<q('.5')
    print('far band components, rounded up to 1e-4:',*[ceil4(v) for v in (core,real,gauss,arc)],
          'total',ceil4(core+real+gauss+arc))
def ceil4(x):
    return f'{(-(-x*10000//1))/10000:.4f}'

if __name__=='__main__':
    main()
