from fractions import Fraction as F
from math import factorial
from arithmetic import iv, min_bound as min, max_bound as max
from chord import bound
iv.dps=35
I=iv.mpf
pi=iv.pi
# Tail of H_l after j=40 and the 31st-order rotation midpoint polynomial.
first=F(3,2)**4 * 6**37 * 41**4/factorial(41)
ratio=F(6,42)*F(42,41)**4
assert ratio<1 and first/(1-ratio)<F(1,2**32)
assert F(27,10)**32/factorial(32)<F(1,2**45)
assert iv.atan2(I('1.05'),I(1))<I('.82') and pi-iv.atan2(I('.5'),I(1))<I('2.7')
assert I(40)/1252<I('.032')
# Radial upper-tail theorem on circle: regular portion and short competitor strip.
m=I(1252);M=iv.sqrt(20/(2*pi));h=I('.08')
core=M*iv.sqrt(pi)/m*(18*I(3)/4+100*I(15)/8+I(1)/2)
tail=M*iv.sqrt(m)*(pi*iv.exp(-I('.0063')*m)+I('.142')*iv.exp(-I('.0028')*m))
gauss=M*iv.exp(-m*h*h)/(h*iv.sqrt(m))
assert core+tail+gauss<I('.853') and m*I('.0028')>I('.5')
assert I('.09')-I('.0625')*I('.032')>I('.0879')
print('Circle total upper',core+tail+gauss)
# The radial seam is below the first mass used in the proof.
b=I('1.8');S=iv.sin(b)/b;c=b*iv.cos(b)/iv.sin(b);maxmass=0
for i in range(1000,1200):
    a=I([I(i)/100,I(i+1)/100]);H=1+2*a+(3*a**2-b**2)/2
    den=S*(a+c)-H*iv.exp(-a)
    assert den>0
    p=1+H*iv.exp(-a)/den
    mass=p*(a**2+b**2)*(1+a+(a**2-b**2)/2-(1+a)*c)/(a+c)
    assert mass<1131
    maxmass=max(maxmass,float(mass.b))
print('Mass at b=1.8, a in [10,12]: largest upper',maxmass)
# Verify the vertical chord bound at a=12 in all 30 left-hand boxes.
mx=0
for k in range(150,180):
    vals,_=bound(12,F(k,100),F(k+1,100),F(9,10))
    assert sum(vals).b<I('.757')
    mx=max(mx,float(sum(vals).b))
print('30 chord boxes, a>=12, 1.5<=b<=1.8: largest upper',mx)
