// Verify stored binary64 hexadecimal dyadic endpoints by exact integer Horner.
// Only GMP required, not MPFR. No floating-point polynomial evaluation.
#include <gmpxx.h>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
#include <stdexcept>
using Poly=std::vector<mpz_class>;
struct Br{double l,u;};
int exact_sign(const Poly& a,double v){
 if(!std::isfinite(v)||!(v>0))throw std::runtime_error("endpoint");
 int e; double f=std::frexp(v,&e); mpz_class p;
 mpz_set_d(p.get_mpz_t(),std::ldexp(f,53));e-=53;
 unsigned long q=0;
 if(e>=0)mpz_mul_2exp(p.get_mpz_t(),p.get_mpz_t(),e);
 else{q=-e;unsigned long z=std::min(q,mpz_scan1(p.get_mpz_t(),0));mpz_tdiv_q_2exp(p.get_mpz_t(),p.get_mpz_t(),z);q-=z;}
 mpz_class h=a.back(),term; unsigned long s=0;
 for(int k=(int)a.size()-2;k>=0;--k){
   s+=q;mpz_mul(h.get_mpz_t(),h.get_mpz_t(),p.get_mpz_t());
   mpz_mul_2exp(term.get_mpz_t(),a[k].get_mpz_t(),s);
   mpz_sub(h.get_mpz_t(),term.get_mpz_t(),h.get_mpz_t());
 }
 return mpz_sgn(h.get_mpz_t());
}
int main(int argc,char**argv){
 if(argc!=3) return 2;
 int N=std::stoi(argv[1]);
 std::ifstream in(argv[2]);if(!in)throw std::runtime_error("open");
 // Generate integer coefficients via exact distinguished-element recurrence.
 std::vector<Poly> P(4),small;P[0]={1};small.push_back(P[0]);std::vector<Br> prev; std::vector<std::vector<Br>> history(5); long long order[5]={};long long roots=0;
 for(int n=1;n<=N;n++){
  int m=n-1,d=n/4;Poly a(d+1);
  for(unsigned k=0;k<P[m%4].size();k++)a[k]=(k+1)*P[m%4][k];
  for(int j=1;j<=3&&j<=m;j++){
   mpz_class c;mpz_bin_uiui(c.get_mpz_t(),m,j);
   const Poly& b=P[(m-j)%4];for(unsigned k=0;k<b.size();k++)a[k+(j==3)]+=c*b[k];
  }
  // Independent block-size recurrence for initial rows.
  if(n<=100){Poly check(d+1);for(int s=1;s<=n;s++){mpz_class c;mpz_bin_uiui(c.get_mpz_t(),n-1,s-1);const Poly& b=small[n-s];for(unsigned k=0;k<b.size();k++)check[k+(s>=4)]+=c*b[k];}if(check!=a)throw std::runtime_error("independent recurrence mismatch");small.push_back(a);}
  if(a.front()<=0||a.back()<=0)throw std::runtime_error("coefficients");
  std::vector<Br> curr;
  for(int j=0;j<d;j++){
   int nn,jj,sl,su;std::string ls,us;
   if(!(in>>nn>>jj>>ls>>us>>sl>>su)||nn!=n||jj!=j+1||sl!=(j%2?-1:1)||su!=-sl)throw std::runtime_error("record");
   char *le,*ue;double l=std::strtod(ls.c_str(),&le),u=std::strtod(us.c_str(),&ue);
   if(*le||*ue||!(0<l&&l<u)||!std::isfinite(u))throw std::runtime_error("dyadic endpoint");
   if((j&&!(curr.back().u<l))||(j&&prev[j-1].u>l)||(j<(int)prev.size()&&u>prev[j].l))throw std::runtime_error("root ordering");
   for(int h=1;h<=4&&h<=n;h++){const auto& old=history[(n-h)%5]; if(j<(int)old.size()){if(u>old[j].l)throw std::runtime_error("gap upper ordering");++order[h];} if(j&&j-1<(int)old.size()){if(old[j-1].u>l)throw std::runtime_error("gap lower ordering");++order[h];}}
   curr.push_back({l,u});roots++;
  }
  int fail=0;
 #pragma omp parallel for reduction(+:fail) schedule(dynamic,8)
 for(int j=0;j<d;j++){int sl=j%2?-1:1;if(exact_sign(a,curr[j].l)!=sl||exact_sign(a,curr[j].u)!=-sl)fail++;}
 if(fail)throw std::runtime_error("integer endpoint sign mismatch");
 P[n%4]=std::move(a);history[n%5]=curr;prev=std::move(curr);
  if(n%100==0||n==N)std::cout<<"INTEGER PASS "<<n<<" roots="<<roots<<std::endl;
 }
 for(int h=1;h<=4;h++)std::cout<<"GAP "<<h<<" strict inequalities "<<order[h]<<"\n";
 std::string extra;if(in>>extra)throw std::runtime_error("extra records");
 std::cout<<"COMPLETE exact integer verification through "<<N<<", "<<roots<<" intervals, "<<2*roots<<" signs; adjacent interlacing and degree verified. Independent block recurrence through 100.\n";
}
