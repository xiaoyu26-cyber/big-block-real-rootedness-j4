// MPFI interval verification of the scaled saddle chart on .032 <= a <= 4.
// Compile with -std=c++17 -O2 -ffp-contract=off (no fast-math).
#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <complex>
#include <iostream>
#include <limits>
#include <map>
#include <stdexcept>
#include <utility>
using std::min; using std::max;
#include <immintrin.h>
#include <iomanip>
#include <cfenv>
#include <cstdint>
#include <cstdlib>
constexpr int N=40;
constexpr int mass=1252;
struct I {double l,r; I(double x=0):l(x),r(x){assert(std::isfinite(x));}
 I(double x,double y):l(x),r(y){assert(std::isfinite(x)&&std::isfinite(y)&&x<=y);}};
struct Pair {double l,r;};
extern "C" Pair eval(int,Pair,Pair);
I mpfi(int k,I x,I y=I(0)){Pair z=eval(k,{x.l,x.r},{y.l,y.r});return I(z.l,z.r);}
I operator+(I a,I b){return mpfi(0,a,b);}
I operator-(I a,I b){return mpfi(1,a,b);}
I operator*(I a,I b){return mpfi(2,a,b);}
I operator/(I a,I b){return mpfi(3,a,b);}

I operator-(I a){return I(-a.r,-a.l);}
I hull(I a,I b){return {min(a.l,b.l),max(a.r,b.r)};}
I rat(int n,int d){return I(n)/I(d);}
double mag(I x){return max(std::abs(x.l),std::abs(x.r));}
struct Z{I x,y;Z(I x=0,I y=0):x(x),y(y){}};
Z operator+(Z a,Z b){return {a.x+b.x,a.y+b.y};}
Z operator-(Z a,Z b){return {a.x-b.x,a.y-b.y};}
Z operator*(Z a,Z b){return {a.x*b.x-a.y*b.y,a.x*b.y+a.y*b.x};}
Z operator*(Z a,I b){return {a.x*b,a.y*b};}
Z conj(Z a){return {a.x,-a.y};}
I norm2(Z a){return I(mag(a.x))*mag(a.x)+I(mag(a.y))*mag(a.y);}
I W(0,rat(1,mass).r);
const double rem=0x1p-32; // bounds the discarded H_j tail, orders 0..4; see seams.py
Z inflate(Z z,double eps){return z+Z(I(-eps,eps),I(-eps,eps));}
using Terms=std::array<Z,N+1>;
const Z one{I(1)};
struct Model{
    I a,r; Z x; Terms A{}, H{};
    Model(I a0,I r0):a(a0),r(r0),x(1,r0){
        Z z=x*a;
        A[1]=z; A[2]=A[1]*z*(I(1)/I(2)); A[3]=A[2]*z*(I(1)/I(3));
        H[4]=(x*x)*(x*x)*(I(1)/I(24));
        for(int j=5;j<=N;j++)H[j]=H[j-1]*z*(I(1)/I(j));
    }
    Z e(int k) const {Z t;for(int j=1;j<=3;j++){int power=1;for(int h=0;h<k;h++)power*=j;t=t+A[j]*I(power);}return t*W;}
    Z h(int k) const { Z t;for(int j=4;j<=N;j++){int power=1;for(int h=0;h<k;h++)power*=j;t=t+H[j]*I(power);}return inflate(t,rem);}
    I D()const{Z E=e(1), H1=h(1);return E.y*H1.x+(I(1)-E.x)*H1.y;}
    I DrNum()const{ // (1+r^2) times D_r
        Z E=e(1),H1=h(1),ix(r,1),Ep=e(2)*ix,Hp=h(2)*ix;
        return Ep.y*H1.x+E.y*Hp.x-Ep.x*H1.y+(I(1)-E.x)*Hp.y;
    }
};
// Each j is independently enclosed on the whole actual interval by MPFI.
const Terms& rotations(int l,int r){
    static std::map<std::pair<int,int>,Terms> cache;
    auto key=std::make_pair(l,r);auto it=cache.find(key);
    if(it!=cache.end())return it->second;
    I u=hull(rat(l,1000000),rat(r,1000000));
    Terms result{};
    for(int j=1;j<=N;j++){I q=u*I(j);result[j]=Z(mpfi(7,q),mpfi(6,q));}
    return cache.emplace(key,result).first->second;
}
long farboxes=0,localboxes=0,competitor=0;
double comp_upper=-1,rest_upper=-1;

struct Angular{
    Terms c{}; I tail;
    Angular(const Model& f,I v){
        for(int j=1;j<=3;j++)c[j]=f.A[j]*W;
        for(int j=4;j<=N;j++)c[j]=f.H[j]*(-v);
        tail=I(rem)*v;
    }
    Z sum(int u,int v,int k,bool gap) const{
        const auto& rot=rotations(u,v); Z val;
        for(int j=1;j<=N;j++){
            int weight=1;for(int h=0;h<k;h++)weight*=j;
            Z t=gap ? rot[j]-one:rot[j];val=val+(c[j]*t)*I(weight);
        }
        return inflate(val,(I(gap?2:1)*tail).r);
    }
    void check(int l,int r,bool remote,int depth=0)const{
        bool ok;
        if(remote){
    bool strip=l>=1500000 && r<=1642000;
    const auto &rt=rotations(l,r); I g=0;
    for(int j=1;j<=N;j++)g=g+(c[j].x*(rt[j].x-I(1))-c[j].y*rt[j].y);
    double v=(g+I(2)*tail).r;
    ok=v<-(strip ? rat(28,10000).r : rat(63,10000).r);
    if(ok && strip){++competitor;comp_upper=max(comp_upper,v);}
    else if(ok){rest_upper=max(rest_upper,v);}
}
        else{
            bool core=l>=-80000 && r<=80000;
            ok=sum(l,r,2,false).x.l>(core?2.:rat(1,5).r);
            if(core && ok)ok=norm2(sum(l,r,3,false)).r<3600 && norm2(sum(l,r,4,false)).r<432*432;
        }
        if(ok){if(remote)farboxes++;else localboxes++;return;}
        if(depth>=22 || r-l<=1){std::cerr<<"angle "<<l<<" "<<r<<" (remote="<<remote<<")\n";throw std::runtime_error("angle enclosure");}
        int mid=(l+r)/2;check(l,mid,remote,depth+1);check(mid,r,remote,depth+1);
    }
};
int main(){
    static_assert(std::numeric_limits<double>::is_iec559);
    assert((_mm_getcsr() & ((1<<15)|(1<<6)))==0);
    assert(std::fegetround()==FE_TONEAREST);
    std::cout<<std::setprecision(17)<<"MXCSR="<<_mm_getcsr()<<std::endl;
    int checked=0;
    for(int slab=0;slab<8;slab++){
    W=hull(rat(slab,8*mass),rat(slab+1,8*mass));
    I previous;
    int count=0;
    for(int i=32;i<4000;i++){
        I a=hull(rat(i,1000),rat(i+1,1000));
        int lab, idx, left, right;
        if(!(std::cin>>lab>>idx>>left>>right) || lab!=slab || idx!=i || left>=right)std::abort();
        I lo=rat(left,10000000),hi=rat(right,10000000);
        assert(Model(a,lo).D().l>0 && Model(a,hi).D().r<0);
        I r=hull(lo,hi);Model f(a,r);
        assert(r.l>.5 && r.r<rat(105,100).l && (I(1)+r*r).r<2.25);
        assert(f.DrNum().r<0);
        if(count)assert(Model(rat(i,1000),hull(r,previous)).DrNum().r<0);
        else{I seam=hull(r,I((I(1)-rat(14,100)*rat(32,1000)).l,(I(1)-rat(12,100)*rat(32,1000)).r));assert(Model(rat(32,1000),seam).DrNum().r<0);}
        previous=r;
        Z E=f.e(1), h=f.h(1);I v=(E.x-I(1))/h.x;
        Z Q=f.e(2)-f.h(2)*v;
        assert(v.l>0 && Q.x.l>0 && norm2(Q).r<400 && ((h*f.x)*conj(Q)).x.r<0);
        if(i==3999)assert((r*I(4)).l>2.25 && (r*I(4)).r<2.9);
        Angular g(f,v);
        try{
            g.check(-820000,-200000,true);g.check(200000,1500000,true);g.check(1500000,1642000,true);g.check(1642000,2700000,true);
            g.check(-200000,-80000,true);g.check(-80000,80000,false);g.check(80000,200000,true);
        }catch(...){std::cerr<<"a index "<<i<<" bracket "<<r.l<<" "<<r.r<<"\n";throw;}
        count++; checked++;
        if(i%500==499)std::cout<<"through "<<i+1<<" /1000, boxes "<<localboxes<<" "<<farboxes<<std::endl;
    }
    std::cout<<"PASS slab "<<slab<<" radial boxes "<<count<<" radial boxes, "<<localboxes<<" local and "<<farboxes<<" far boxes; m >= "<<mass<<std::endl;
    }
std::string extra; assert(!(std::cin >> extra));
assert(checked==31744);
std::cout<<"FULL CHECKED PARAMETERS "<<checked<<" competitor accepted "<<competitor<<" max competitor gap upper "<<comp_upper<<" max other gap upper "<<rest_upper<<std::endl;
}
