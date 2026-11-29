import sympy as s
a,b,p,T,m,X,Y,r,k,w,S,c=s.symbols('a b p T m X Y r k w S c',real=True)
d=a*a+b*b;M=1+a;C=M+(a*a-b*b)/2;H=C+a*M;K=C-M*c
def eq(x):
    assert s.cancel(s.expand(x))==0
mu=d*(S-M*(p/T))
eq(mu/d-S+M*p/T)
eq((p*H/(a+c)-p*M)*d-p*d*K/(a+c))
rho2=a*a+Y*Y
P=lambda X:s.Rational(2,3)*X**3+X**2+(1-rho2/2)*X-rho2/2
eq(P(a)-P(X)-(a-X)*(s.Rational(2,3)*(X+a/2+s.Rational(3,4))**2+(a+s.Rational(5,4)-Y**2)/2))
sb=s.Function('S')(b);R=sb-(1+a)*s.exp(-a);den=1+d*M*w
D=a*sb+s.cos(b)-H*s.exp(-a)-H*d*R*w/den
db=a*sb.diff(b)-s.sin(b)+b*s.exp(-a)-w*((-b*d+2*b*H)*R+H*d*sb.diff(b))/den+w*w*H*d*R*2*b*M/den**2
eq(s.diff(D,b)-db)
x=1+s.I*r
eq(s.im(x**4).subs(r,1-a*k)-4*a*(1-a*k)*k*(2-a*k))
eq((1+r*r)*s.I/x-(r+s.I))
eq(-s.Rational(9,100)*a+s.Rational(1,2)*a*X-X**2-
   (-(s.Rational(9,100)-a/16)*a-(X-a/4)**2))
print('PASS chart elimination, arc identity, D_b, Im x^4 regularization, radial derivative, completed competing square')
