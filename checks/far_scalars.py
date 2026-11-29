"""Check Far-chord constants anew, with directed transcendental functions."""
from mpfi_backend import I,iv
T=I(116);D=I('14.5');g=I('.35');h=I('.4')
core=iv.sqrt(iv.pi)/T*(3/(80*g**I('2.5'))+15/(256*g**I('3.5')))
real=I('3.6')*iv.sqrt(T)*iv.exp(-g*T*h*h)
tail=iv.exp(-g*T*h*h)/(g*h*iv.sqrt(T))
arc=4*D**2*iv.exp(-I('.53')*D)
assert g*T*h*h>I('.5') and I('.53')*D>2
total=core+real+tail+arc
assert total<I('.4894')
print('MPFI far chord (core,real,Gaussian,arc,total)',core,real,tail,arc,total)
P=I(1)/13
beta=(1-I('.36')/2)*iv.sin(I('1.5'))/I('1.5')-P
assert beta>0
print('near beta lower',beta.a)
