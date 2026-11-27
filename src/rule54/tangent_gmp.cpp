// Integer contraction of the precomputed Sutherland residual. Each schedule
// entry is a sum of signed products in two named arrays of GMP integers.
#include <gmpxx.h>
#include <cstdint>
#include <cstring>
#include <utility>
#include <vector>

namespace {
struct Term { int a, b, coefficient; };
using Formula = std::vector<Term>;
struct Schedule {
    std::vector<Formula> e, d, source, derivative;
    std::vector<std::pair<int,int>> equalities;
    int lsize, hsize, xsize, last;
    std::vector<mpz_class> l, h, x, evalues, dvalues, source_values, derivative_values;
};
void evaluate(const std::vector<Formula>& forms, const std::vector<mpz_class>& a,
              const std::vector<mpz_class>& b, std::vector<mpz_class>& result) {
    result.resize(forms.size());
    mpz_class extra;
    for (std::size_t i=0;i<forms.size();++i) {
        auto z=result[i].get_mpz_t();
        mpz_set_ui(z,0);
        for (const auto& term : forms[i]) {
            auto av=a[term.a].get_mpz_t(), bv=b[term.b].get_mpz_t();
            if (term.coefficient==1) mpz_addmul(z,av,bv);
            else if (term.coefficient==-1) mpz_submul(z,av,bv);
            else {
                mpz_mul(extra.get_mpz_t(),av,bv);
                mpz_mul_si(extra.get_mpz_t(),extra.get_mpz_t(),term.coefficient);
                mpz_add(z,z,extra.get_mpz_t());
            }
        }
    }
}
bool read_integer(const unsigned char*& bytes,const unsigned char* end,mpz_class& value) {
    if(end-bytes<4)return false;
    std::int32_t n=0;
    std::memcpy(&n,bytes,4);bytes+=4;
    const auto length=static_cast<std::size_t>(n<0?-static_cast<std::int64_t>(n):n);
    if(static_cast<std::size_t>(end-bytes)<length)return false;
    mpz_import(value.get_mpz_t(),length,-1,1,0,0,bytes);bytes+=length;
    if(n<0)mpz_neg(value.get_mpz_t(),value.get_mpz_t());
    return true;
}
}

extern "C" void* make_schedule(const int* start) {
    auto* plan=new Schedule;
    const int* cur=start;
    plan->lsize=*cur++;plan->hsize=*cur++;plan->xsize=*cur++;plan->last=*cur++;
    for(auto* table:{&plan->e,&plan->d,&plan->source,&plan->derivative}) {
        const int count=*cur++;table->resize(count);
        for(auto& expression:*table){
            const int size=*cur++;expression.reserve(size);
            for(int k=0;k<size;++k) {
                expression.push_back({cur[0],cur[1],cur[2]});cur+=3;
            }
        }
    }
    const int neq=*cur++;
    for(int i=0;i<neq;++i){plan->equalities.emplace_back(cur[0],cur[1]);cur+=2;}
    plan->l.resize(plan->lsize);plan->h.resize(plan->hsize);plan->x.resize(plan->xsize);
    return plan;
}
extern "C" void free_schedule(void* ptr) {delete static_cast<Schedule*>(ptr);}
extern "C" int run_schedule(void* ptr,const unsigned char* buf,std::size_t length){
    auto& v=*static_cast<Schedule*>(ptr);auto cur=buf;auto end=buf+length;
    for(auto* arr:{&v.l,&v.h,&v.x})
        for(auto& x:*arr)if(!read_integer(cur,end,x))return -1;
    mpz_class hden,lambda,scale,lhs,rhs,zero;
    if(!read_integer(cur,end,hden)||!read_integer(cur,end,lambda)||cur!=end)return -1;
    evaluate(v.e,v.l,v.l,v.evalues);
    evaluate(v.d,v.l,v.evalues,v.dvalues);
    evaluate(v.source,v.h,v.dvalues,v.source_values);
    evaluate(v.derivative,v.x,v.l,v.derivative_values);
    scale=hden*v.l[v.last]*v.l[v.last];
    for(auto [a,b]:v.equalities){
        lhs=a<0?zero:v.derivative_values[a];
        rhs=b<0?zero:v.source_values[b];
        lhs*=scale;rhs*=lambda;
        if(lhs!=rhs)return 0;
    }
    return 1;
}

// Elements of the quadratic algebra Z[Y]/(Y^2-radicand) are stored as two
// coefficient arrays. Accumulate the imaginary-imaginary terms before a
// single multiplication by the radicand per output coordinate.
namespace {
using Integers = std::vector<mpz_class>;
void quadratic_evaluate(const std::vector<Formula>& forms,
                        const Integers& a, const Integers& b,
                        const Integers& c, const Integers& d,
                        const mpz_class& radicand,
                        Integers& real, Integers& imag) {
    real.resize(forms.size()); imag.resize(forms.size());
    mpz_class imaginary_product, extra;
    auto add_product = [&](mpz_class& target, const mpz_class& x,
                           const mpz_class& y, int coefficient) {
        if (!mpz_sgn(x.get_mpz_t()) || !mpz_sgn(y.get_mpz_t())) return;
        if (coefficient == 1) mpz_addmul(target.get_mpz_t(),x.get_mpz_t(),y.get_mpz_t());
        else if (coefficient == -1) mpz_submul(target.get_mpz_t(),x.get_mpz_t(),y.get_mpz_t());
        else {
            mpz_mul(extra.get_mpz_t(),x.get_mpz_t(),y.get_mpz_t());
            mpz_addmul_ui(target.get_mpz_t(),extra.get_mpz_t(),coefficient > 0 ? coefficient : 0);
            if (coefficient < 0) mpz_submul_ui(target.get_mpz_t(),extra.get_mpz_t(),-coefficient);
        }
    };
    for (std::size_t i=0; i<forms.size(); ++i) {
        real[i]=0; imag[i]=0; imaginary_product=0;
        for (const auto& term : forms[i]) {
            const int l=term.a, r=term.b, k=term.coefficient;
            add_product(real[i],a[l],c[r],k);
            add_product(imaginary_product,b[l],d[r],k);
            add_product(imag[i],a[l],d[r],k);
            add_product(imag[i],b[l],c[r],k);
        }
        mpz_addmul(real[i].get_mpz_t(),imaginary_product.get_mpz_t(),radicand.get_mpz_t());
    }
}
}
extern "C" int run_quadratic_schedule(void* ptr,const unsigned char* buf,std::size_t length) {
    auto& v=*static_cast<Schedule*>(ptr); auto cur=buf; auto end=buf+length;
    Integers li(v.lsize),xi(v.xsize),ei,di,si,ti;
    for (auto* arr:{&v.l,&li,&v.h,&v.x,&xi})
        for (auto& x:*arr) if(!read_integer(cur,end,x)) return -1;
    mpz_class hden,lambda,radicand;
    if(!read_integer(cur,end,hden)||!read_integer(cur,end,lambda)
       ||!read_integer(cur,end,radicand)||cur!=end) return -1;
    quadratic_evaluate(v.e,v.l,li,v.l,li,radicand,v.evalues,ei);
    quadratic_evaluate(v.d,v.l,li,v.evalues,ei,radicand,v.dvalues,di);
    evaluate(v.source,v.h,v.dvalues,v.source_values);
    evaluate(v.source,v.h,di,si);
    quadratic_evaluate(v.derivative,v.x,xi,v.l,li,radicand,v.derivative_values,ti);
    const mpz_class scale0=hden*(v.l[v.last]*v.l[v.last]+radicand*li[v.last]*li[v.last]);
    const mpz_class scale1=2*hden*v.l[v.last]*li[v.last];
    const mpz_class scaleD=scale1*radicand, zero=0;
    for(auto [a,b]:v.equalities) {
        const auto& x=a<0?zero:v.derivative_values[a];
        const auto& y=a<0?zero:ti[a];
        const auto& s=b<0?zero:v.source_values[b];
        const auto& t=b<0?zero:si[b];
        if(scale0*x+scaleD*y!=lambda*s || scale1*x+scale0*y!=lambda*t) return 0;
    }
    return 1;
}
