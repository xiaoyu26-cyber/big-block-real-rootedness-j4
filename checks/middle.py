"""Contour on 4 <= Re z <= 10 and the three connections to the neighboring charts."""
from arithmetic import iv, min_bound as min, max_bound as max
from scipy.optimize import brentq
import math
iv.dps=35
I=iv.mpf
def box(l,r): return I([l,r])
def S(b): return iv.sin(b)/b
def data(a,b,w):
    d=a*a+b*b; H=1+2*a+(3*a*a-b*b)/2; em=iv.exp(-a)
    R=S(b)-(1+a)*em; den=1+d*(a+1)*w
    D=a*S(b)+iv.cos(b)-H*em-H*d*R*w/den
    Sp=(iv.cos(b)-S(b))/b
    Db=a*Sp-iv.sin(b)+b*em-w*((-b*d+2*b*H)*R+H*d*Sp)/den+w*w*H*d*R*2*b*(a+1)/den**2
    return D,Db,R,d
def guess(a,w):
    def fun(b):
        d=a*a+b*b;H=1+2*a+(3*a*a-b*b)/2; s=math.sin(b)/b;em=math.exp(-a)
        return a*s+math.cos(b)-H*em-H*d*(s-(1+a)*em)*w/(1+d*(a+1)*w)
    return brentq(fun,2.20,2.94)
def run():
    pi=iv.pi
    maxerr=0; candidates=0; uncertain=0
    # D decreases throughout each bracket; uniqueness in the union at adjacent endpoints.
    for slab in range(12):
        w=box(I(slab)/(12*1252),I(slab+1)/(12*1252))
        prev=None
        for i in range(200,500):
            a=box(I(i)/50,I(i+1)/50)
            bc=round(guess((i+.5)/50,(slab+.5)/(12*1252))*100000)
            rad=100
            while True:
                l,u=I(bc-rad)/100000,I(bc+rad)/100000
                if data(a,l,w)[0]>0 and data(a,u,w)[0]<0: break
                rad*=2
                assert rad<64000
            b=box(l,u)
            _,Db,R,d=data(a,b,w)
            assert Db<0 and R>0 and b.a>I('2.1') and b.b<I('2.99')
            if prev is not None: assert data(I(i)/50,box(min(prev.a,b.a),max(prev.b,b.b)),w)[1]<0
            prev=b
            if i==200: assert data(I(4),box(min(I('2.25').a,b.a),max(I('2.9').b,b.b)),w)[1]<0
            em=iv.exp(-a)
            mu=d*R/(1+d*(a+1)*w)  # m/T
            invT=mu*w; pT=em+invT
            T=1/invT.b
            # Geometry and concavity in y^2.
            assert mu.b/a.a**4<1/(2*pi**2)
            assert a.a>b.b and S(b).a>pT.b
            assert iv.cos(b).b<0
            arc_loss=max(I(0),((pi**2-a.a-I('1.25'))/2).b)
            assert pT.b*arc_loss*(1+a.b+iv.sqrt(a.b**2+pi**2))<1
            c3=(1+pT.b+2*mu.b/a.a**3)/6
            c4=(1+6*mu.b/a.a**4)/24
            M=iv.sqrt((1+pT.b*(1+iv.sqrt(d.b))+mu.b/d.a)/(2*pi))
            best=I(1000)
            for hh in ('.22','.30','.36','.43','.50','.57'):
                h=I(hh)
                if (b.b+h>=pi) is None:uncertain+=1
                if not b.b+h<pi:continue
                # Curvature on [b-h,b+h], using y<=pi<a.
                gl=(pT.a*(1+a.a)-iv.cos(b.a-h)+mu.a*(a.a**2-pi**2)/(a.b**2+pi**2)**2)/2
                gr=(pT.a*(1+a.a)-iv.cos(b.a)+mu.a*(a.a**2-pi**2)/(a.b**2+pi**2)**2)/2
                if (gl<=0) is None or (gl*T*h*h<=I('.5')) is None:uncertain+=1
                if not (gl>0 and gl*T*h*h>I('.5')):continue
                candidates+=1
                ce=M*iv.sqrt(pi)/T*sum(c4*3/(8*g**I('2.5'))+c3**2*15/(32*g**I('3.5')) for g in (gl,gr))
                real=M*iv.sqrt(T)*(b.b*iv.exp(-gl*T*h*h)+(pi-b.a)*iv.exp(-gr*T*h*h))
                gauss=M*iv.exp(-gl*T*h*h)/(gl*h*iv.sqrt(T))
                # On [b,pi] full curvature >=2gr. Arc is below endpoint.
                dist=pi-b.b
                assert gr*T*dist**2>I('.5')
                arc=M*pi*iv.sqrt(a.b**2+pi**2)*iv.sqrt(T)*iv.exp(-gr*T*dist**2)
                val=(ce+real+gauss+arc).b
                best=min(best,val)
            if not best<I('.379'):raise ValueError((i,slab,b,T,best))
            maxerr=max(maxerr,float(best))
    print('qualifying candidates',candidates,'ambiguous comparisons',uncertain)
    print('PASS 3600 contour boxes, m>=1252, maximum upper bound',maxerr)
if __name__=='__main__':run()
