// Independent exact solver by the final size of the block of n.
// Input is the original gzip table after decompression; no floating conversion.
#include <gmpxx.h>
#include <algorithm>
#include <cctype>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
using Row = std::vector<mpz_class>;
using std::runtime_error;

mpq_class hexq(const std::string& s) {
    auto p=s.find('p');
    if(s.rfind("0x",0)!=0 || p==s.npos) throw runtime_error("hex syntax");
    auto d=s.substr(2,p-2); auto dot=d.find('.');
    int decimals=0;
    if(dot!=d.npos) { decimals=int(d.size()-dot-1); d.erase(dot,1); }
    if(d.empty() || !std::all_of(d.begin(),d.end(),[](unsigned char c){return std::isxdigit(c);})) throw runtime_error("digits");
    auto e=s.substr(p+1); std::size_t used=0; int exponent=std::stoi(e,&used);
    if(used!=e.size() || exponent < -1200 || exponent>1200 || decimals>32) throw runtime_error("exponent");
    int shift=exponent-4*decimals;
    mpz_class num(d,16),den=1;
    if(shift>=0) num <<= shift; else den <<= -shift;
    mpq_class q(num,den); q.canonicalize(); return q;
}
int sign_at(const Row& a,const mpq_class& v) {
    const auto p=v.get_num(),den=v.get_den();
    if(mpz_popcount(den.get_mpz_t())!=1) throw runtime_error("dyadic");
    auto bits=mpz_scan1(den.get_mpz_t(),0); mp_bitcnt_t shift=0;
    mpz_class h=a.back(),c;
    for(size_t j=a.size()-1;j>0;--j) {
        shift+=bits; mpz_mul_2exp(c.get_mpz_t(),a[j-1].get_mpz_t(),shift);
        mpz_submul(c.get_mpz_t(),h.get_mpz_t(),p.get_mpz_t()); swap(h,c);
    }
    return sgn(h);
}
int main(int argc,char** argv) {
    if(argc!=2) return 2;
    std::ifstream f(argv[1]); if(!f) throw runtime_error("open");
    std::vector<Row> rows(1,Row{1}); std::vector<mpq_class> seam;
    long count=0,overlap=0,coeffs=1;
    for(int n=1;n<=1254;++n) {
        Row row(n/4+1); mpz_class c=1;
        for(int j=1;j<=n;++j) {
            const Row& old=rows[n-j];
            for(size_t k=0;k<old.size();++k)
                mpz_addmul(row[k+(j>=4)].get_mpz_t(),c.get_mpz_t(),old[k].get_mpz_t());
            c*=n-j; mpz_divexact_ui(c.get_mpz_t(),c.get_mpz_t(),j);
        }
        if(!std::all_of(row.begin(),row.end(),[](const mpz_class& q){return q>0;})) throw runtime_error("positivity");
        if(n<=1250) {
            mpq_class previous=0;
            for(int j=1;j<=n/4;++j) {
                int nn,jj,sl,su; std::string l,u;
                if(!(f>>nn>>jj>>l>>u>>sl>>su) || nn!=n || jj!=j) throw runtime_error("record");
                auto lo=hexq(l),hi=hexq(u); int expected=j%2?1:-1;
                if(!(previous<lo && lo<hi) || sl!=expected || su!=-expected) throw runtime_error("order or meta");
                if(sign_at(row,lo)!=sl || sign_at(row,hi)!=su) throw runtime_error("wrong sign");
                previous=hi; if(n==1250) seam.push_back(hi); ++count;
            }
        } else {
            if(seam.size()!=312) throw runtime_error("seam length");
            for(size_t j=0;j<seam.size();++j) {
                if(sign_at(row,seam[j])!=(j%2?1:-1)) throw runtime_error("seam sign");
                ++overlap;
            }
        }
        coeffs+=row.size(); rows.push_back(std::move(row));
        if(n%250==0 || n>=1251) std::cout<<"n="<<n<<" intervals="<<count<<" seam_signs="<<overlap<<std::endl;
    }
    std::string extra;
    if(f>>extra || count!=195000 || overlap!=1248) throw runtime_error("record count");
    std::cout<<"PASS exact all-block-size construction, "<<coeffs<<" positive coefficients, "<<2*count<<" finite signs, "<<overlap<<" overlap signs"<<std::endl;
}
