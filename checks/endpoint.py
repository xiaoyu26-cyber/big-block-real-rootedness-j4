from arithmetic import iv, min_bound as min, max_bound as max
from math import factorial
iv.dps=35
I,J=iv.mpf,iv.mpc
A=I([0,'.032']); w=I([0,I(1)/1252]); k=I(['.12','.14']); r=1-A*k; x=J(1,r)
# R_l(a,x)=(H_l-x^4*4^l/24)/a, includes a=0
N=18
for l in range(5):
    tail=I('1.5')**4*I('1.5')**(N-3)*I('.032')**(N-4)*(N+1)**l/factorial(N+1)
    assert I('.048')*(I(N+2)/I(N+1))**l/(N+2)<I('.01')
    assert tail/I('.99')<I('1e-20')
err=J(I(['-1e-20','1e-20']),I(['-1e-20','1e-20']))
def R(a,x,l):
    v=J(0)
    for j in range(N,4,-1):v=v*a*x+I(j)**l/factorial(j)
    return x**5*v+err
def H(a,x,l):return x**4*I(4)**l/24+a*R(a,x,l)
def Ap(a,x,l):return x+I(2)**l*a*x**2/2+I(3)**l*a*a*x**3/6

def chart(a,k):
    r=1-a*k;x=J(1,r);E=w*Ap(a,x,1);h=H(a,x,1)
    im=4*r*k*(1+r)/6+R(a,x,1).imag
    return E.imag*h.real+(1-a*E.real)*im
print('bracket',chart(A,I('.12')),chart(A,I('.14')))
assert chart(A,I('.12'))<0 and chart(A,I('.14'))>0
h1=H(A,x,1); h2=H(A,x,2); E=w*A*Ap(A,x,1); Ep=J(0,1)*w*A*Ap(A,x,2)/x;Hp=J(0,1)*h2/x
Dr=Ep.imag*h1.real+E.imag*Hp.real-Ep.real*h1.imag+(1-E.real)*Hp.imag
print('Dr',Dr);assert Dr<0
W=(E.real-1)/h1.real;Qc=w*A*Ap(A,x,2)-W*h2
print('W,Qc',W,Qc);assert W>0 and Qc.real>0 and abs(Qc)<20 and (h1*x/Qc).real<0 and (Qc/x**2).imag<0
# endpoint sign, phase
imC=w*Ap(A,x,0).imag-W*(4*r*k*(1+r)/24+R(A,x,0).imag)
print('Im C/a',imC);assert imC<0
assert abs(Qc.imag)/Qc.real<I('.1')
assert 40*I('.14')/(1+I('.99552')**2)+I('.05')<I('2.862573')<iv.pi
# competitor gap normalized by a and angular derivative normalized by a
ix=J(0,1)*x
Delta=[w*(Ap(A,ix,l)-Ap(A,x,l))-W*(R(A,ix,l)-R(A,x,l)) for l in range(2)]
print('competitor gap/a, derivative/a',Delta[0].real,-Delta[1].imag)
assert Delta[0].real < -I('.09') and abs(Delta[1].imag)< I('.5')
# curvature both peak neighborhoods, core bound
rot=lambda u:J(iv.cos(u),iv.sin(u))
for peak in (x,ix):
    for j in range(40):
        u=I([I(j-20)/100,I(j-19)/100]);xx=peak*rot(u)
        Q=w*A*Ap(A,xx,2)-W*H(A,xx,2)
        assert Q.real>2,(j,Q)
        if peak is x and 12<=j<28:
            assert abs(w*A*Ap(A,xx,3)-W*H(A,xx,3))/6<10
            assert abs(w*A*Ap(A,xx,4)-W*H(A,xx,4))/24<18
# outside neighborhoods: direct gap, upper semicircle ranges u in [-.8,2.4]
C0=w*A*Ap(A,x,0)-W*H(A,x,0)
def gap(u):
    xx=x*rot(u);return (w*A*Ap(A,xx,0)-W*H(A,xx,0)-C0).real
# avoid pi/2 +/- .2 using rational outer far intervals slightly overlapping neighborhood
stack=[(-80000,-20000),(20000,137100),(177050,240000)] # endpoints check actual overlap
assert I('1.371')>iv.pi/2-I('.2') and I('1.7705')<iv.pi/2+I('.2')
assert iv.atan2(r,I(1))<I('.8') and iv.pi-iv.atan2(r,I(1))<I('2.4')
count=0
while stack:
    l,b=stack.pop();g=gap(I([I(l)/100000,I(b)/100000]))
    if g<-I('.0063'):count+=1;continue
    assert b-l>1,(l,b,g)
    c=(l+b)//2;stack.extend([(l,c),(c,b)])
print('far boxes',count)
# competitor gaussian: -0.09 a + .5 a u - u² <= -(.09-.0625*.032)a -(u-.25a)^2 (one side); integrate both half-lines <=2 sqrt(pi)
M=iv.sqrt(20/(2*iv.pi));m=I(1252);h=I('.08')
err0=M*iv.sqrt(iv.pi)/m*(18*I(3)/4+100*I(15)/8+I(1)/2)+iv.pi*M*iv.sqrt(m)*iv.exp(-I('.0063')*m)+M*iv.exp(-m*h*h)/(h*iv.sqrt(m))
err_comp=2*M*iv.sqrt(iv.pi)*iv.exp(-I('.0879')*40)
print('error bounds',err0,err_comp,err0+err_comp);assert err0+err_comp<I('.772')

print('PASS regularized endpoint, m >= 1252; seam checked by both circular verifiers')

correction = 40*I('.14')/(1+I('.99552')**2)+I('.05')
for residue, bound in enumerate(('.279020','1.064418','1.849816','2.635215')):
    slack = (1+I(residue)/4)*iv.pi-correction
    assert slack > I(bound)
    print('terminal phase slack',residue,slack)
gap_at_seam = I('.032') * Delta[0].real
assert gap_at_seam > I('-.0063') and gap_at_seam < I('-.0028')
print('seam competing gap',gap_at_seam)
