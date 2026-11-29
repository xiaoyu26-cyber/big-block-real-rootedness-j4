import ctypes as ct
from fractions import Fraction
from pathlib import Path
from functools import lru_cache
import math,builtins
lib=ct.CDLL(str(Path(__file__).resolve().with_name('interval_backend.so')))
class Pair(ct.Structure):
    _fields_=[('l',ct.c_double),('r',ct.c_double)]
lib.eval.argtypes=[ct.c_int,Pair,Pair];lib.eval.restype=Pair
lib.rational.argtypes=[ct.c_char_p];lib.rational.restype=Pair
lib.versions.argtypes=[ct.c_int];lib.versions.restype=ct.c_char_p
@lru_cache(4096)
def to_pair(x):
    if isinstance(x,float):return Pair(x,x)
    if isinstance(x,int) and abs(x)<2**53:return Pair(x,x)
    return lib.rational(str(Fraction(x)).encode())
class I:
    __slots__=('p',)
    def __init__(self,x=0):
        if isinstance(x,Pair):self.p=x
        elif isinstance(x,I):self.p=x.p
        elif isinstance(x,(tuple,list)):self.p=Pair(I(x[0]).p.l,I(x[1]).p.r)
        else:self.p=to_pair(x)
        assert self.p.l<=self.p.r
    @property
    def a(self):return I(self.p.l)
    @property
    def b(self):return I(self.p.r)
    def __float__(self):
        assert self.p.l==self.p.r
        return self.p.l
    def __repr__(self):return f'[{self.p.l:.17g},{self.p.r:.17g}]'
    def __add__(self,y):return NotImplemented if isinstance(y,Z) else op(0,self,y)
    __radd__=__add__
    def __sub__(self,y):return NotImplemented if isinstance(y,Z) else op(1,self,y)
    def __rsub__(self,y):return I(y)-self
    def __mul__(self,y):return NotImplemented if isinstance(y,Z) else op(2,self,y)
    __rmul__=__mul__
    def __truediv__(self,y):return NotImplemented if isinstance(y,Z) else op(3,self,y)
    def __rtruediv__(self,y):return I(y)/self
    def __neg__(self):return I(Pair(-self.p.r,-self.p.l))
    def __abs__(self):return op(12,self)
    def __lt__(self,y):return self.p.r<I(y).p.l
    def __le__(self,y):return self.p.r<=I(y).p.l
    def __gt__(self,y):return self.p.l>I(y).p.r
    def __ge__(self,y):return self.p.l>=I(y).p.r
    def __pow__(self,n):
        t=float(I(n))
        if t%1:return op(9,self**int(2*t)) if (2*t)%1==0 else op(8,op(11,self)*n)
        n=int(t)
        if n<0:return 1/(self**(-n))
        if n==0:return I(1)
        if n==1:return self
        p=op(10,self**(n//2))
        return p*self if n%2 else p
def op(k,x=0,y=0):return I(lib.eval(k,I(x).p,I(y).p))
def min_iv(*xs):
    if not any(isinstance(x,I) for x in xs):return min(*xs)
    v=[I(x).p for x in xs];return I(Pair(min(x.l for x in v),min(x.r for x in v)))
def max_iv(*xs):
    if not any(isinstance(x,I) for x in xs):return max(*xs)
    v=[I(x).p for x in xs];return I(Pair(max(x.l for x in v),max(x.r for x in v)))
class Z:
    def __init__(self,x=0,y=0):
        if isinstance(x,Z): self.real,self.imag=x.real,x.imag
        else:self.real,self.imag=I(x),I(y)
    def __repr__(self):return f'({self.real}+i{self.imag})'
    def __abs__(self):return op(5,self.real,self.imag)
    def __add__(self,y):
        y=Z(y);return Z(self.real+y.real,self.imag+y.imag)
    __radd__=__add__
    def __neg__(self):return Z(-self.real,-self.imag)
    def __sub__(self,y):return self+-Z(y)
    def __rsub__(self,y):return Z(y)+-self
    def __mul__(self,y):
        if not isinstance(y,Z):return Z(self.real*y,self.imag*y)
        return Z(self.real*y.real-self.imag*y.imag,self.imag*y.real+self.real*y.imag)
    __rmul__=__mul__
    def __truediv__(self,y):
        if not isinstance(y,Z):return Z(self.real/y,self.imag/y)
        num=self*Z(y.real,-y.imag);return num/(y.real**2+y.imag**2)
    def __pow__(self,n):
        if n==0:return Z(1)
        if n==1:return self
        h=self**(n//2);p=Z(h.real**2-h.imag**2,2*h.real*h.imag)
        return self*p if n%2 else p
class Context:
    mpf=I;mpc=Z;pi=op(13)
    sin=staticmethod(lambda x:op(6,x));cos=staticmethod(lambda x:op(7,x))
    exp=staticmethod(lambda x:op(8,x));sqrt=staticmethod(lambda x:op(9,x))
    atan2=staticmethod(lambda y,x:op(4,y,x))
iv=Context()
