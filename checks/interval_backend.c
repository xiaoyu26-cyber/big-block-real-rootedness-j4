/* LP64 MPFI 1.5 / MPFR 4 ABI, system shared libraries. MPFI works at
   192 bits; export both endpoints by directed conversion to binary64. */
#include <gmp.h>
#include <assert.h>
#include <math.h>
#include <stdlib.h>
typedef struct {long prec; int sign; long exp; mp_limb_t *limbs;} Fr;
typedef struct {Fr l,r;} Fi;
typedef struct {double l,r;} Pair;
extern void mpfi_init2(Fi*,long),mpfi_clear(Fi*);
extern int mpfi_interv_d(Fi*,double,double),mpfi_set_q(Fi*,mpq_srcptr);
extern double mpfr_get_d(const Fr*,int);
extern const char *mpfi_get_version(void),*mpfr_get_version(void);
#define B(f) extern int mpfi_##f(Fi*,const Fi*,const Fi*);
B(add) B(sub) B(mul) B(div) B(atan2) B(hypot)
#define U(f) extern int mpfi_##f(Fi*,const Fi*);
U(sin) U(cos) U(exp) U(sqrt) U(sqr) U(log) U(abs)
extern int mpfi_const_pi(Fi*);
static _Thread_local Fi a,b,c;
static _Thread_local int ready;
static void init(void){if(!ready){mpfi_init2(&a,192);mpfi_init2(&b,192);mpfi_init2(&c,192);ready=1;}}
static Pair export_pair(void){Pair p={mpfr_get_d(&c.l,3),mpfr_get_d(&c.r,2)};assert(isfinite(p.l)&&isfinite(p.r)&&p.l<=p.r);return p;}
Pair rational(const char *s){init();mpq_t q;mpq_init(q);if(mpq_set_str(q,s,10))abort();mpq_canonicalize(q);mpfi_set_q(&c,q);mpq_clear(q);return export_pair();}
Pair eval(int op,Pair x,Pair y){init();mpfi_interv_d(&a,x.l,x.r);mpfi_interv_d(&b,y.l,y.r);
switch(op){case 0:mpfi_add(&c,&a,&b);break;case 1:mpfi_sub(&c,&a,&b);break;case 2:mpfi_mul(&c,&a,&b);break;case 3:assert(y.l>0||y.r<0);mpfi_div(&c,&a,&b);break;case 4:mpfi_atan2(&c,&a,&b);break;case 5:mpfi_hypot(&c,&a,&b);break;case 6:mpfi_sin(&c,&a);break;case 7:mpfi_cos(&c,&a);break;case 8:mpfi_exp(&c,&a);break;case 9:mpfi_sqrt(&c,&a);break;case 10:mpfi_sqr(&c,&a);break;case 11:mpfi_log(&c,&a);break;case 12:mpfi_abs(&c,&a);break;case 13:mpfi_const_pi(&c);break;default:abort();}return export_pair();}
const char* versions(int i){return i==0?mpfi_get_version():i==1?mpfr_get_version():gmp_version;}
