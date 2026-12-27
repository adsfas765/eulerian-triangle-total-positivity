// Independently replay the low-layer certificate with delayed rounding.
// g++ -O3 -std=c++17 check_layers.cpp -lgmpxx -lgmp -o check_layers.exe
#include <gmpxx.h>
#include <algorithm>
#include <cassert>
#include <cstddef>
#include <cstdlib>
#include <iostream>
#include <vector>
#ifdef NDEBUG
#error "Keep all assertions enabled"
#endif
using Z=mpz_class;
using Q=mpq_class;
using std::vector;
int bits(const Z& a){return a==0?0:static_cast<int>(mpz_sizeinbase(a.get_mpz_t(),2));}
Z power(Z a,int n){
    assert(n>=0);
    mpz_pow_ui(a.get_mpz_t(),a.get_mpz_t(),static_cast<unsigned long>(n));return a;
}
Q powq(Q a,int n){
    if(n<0){a=1/a;n=-n;}
    return Q(power(a.get_num(),n),power(a.get_den(),n));
}
Z floor_div(const Z& a,const Z& d){
    assert(d>0);
    Z q;mpz_fdiv_q(q.get_mpz_t(),a.get_mpz_t(),d.get_mpz_t());return q;
}
void submul(Z& cur,const Z& x,const Z& y){
    mpz_submul(cur.get_mpz_t(),x.get_mpz_t(),y.get_mpz_t());
}
void addmul(Z& cur,const Z& x,const Z& y){
    mpz_addmul(cur.get_mpz_t(),x.get_mpz_t(),y.get_mpz_t());
}
struct Interval { Z lo,hi; };
struct Scaled {
    const int b;
    const Z u;
    Scaled(int prec): b(prec),u(Z(1)<<b){}
    Interval box(const Q& a) const {
        assert(a>=0);
        Z v=floor_div(a.get_num()*u,a.get_den());
        return {v,v+1};
    }
    Interval advance(const Interval& x,const Interval& y) const {
        return {(x.lo*y.lo)>>b,1+((x.hi*y.hi)>>b)};
    }
};
struct Row {
    vector<Z> sub; // nonzero part of the strict lower component, stored in reverse
    Z load;        // u f_i
};

void verify(int d) {
    assert(1<=d && d<=64);
    const int a=d+1, M=d, D=8*a, N=std::max(84*a,3*a*a+a), n=N-M;
    const int prec=24*d+88;
    const Scaled S(prec);
    const Z u=S.u;
    const Q r=1+Q(1,a)+Q(1,2*a*a);
    assert(r>1+Q(1,a) && r<Q(2*a+1,2*a-1));
    // A common scale for all exponents. No analytic lower-band shortening.
    const int width=D+d+1;
    vector<Interval> prev(width+1), next(width+1), scale(width);
    for(int k=0;k<width;++k) scale[k]=S.box(powq(r,k-D));
    prev[width-1]=S.box(powq(r,d*(d+1)/2)/a);
    Interval rm={u,u}, ri=S.box(1/r);
    vector<vector<Z>> input(n);
    Z err=0;
    for(int m=1;m<N;++m) {
        rm=S.advance(rm,ri);
        const int head=std::max(0,D+d-m);
        for(int k=head;k<width;++k) {
            int c=a+D-k;
            Z w=(prev[k].lo*scale[k].lo+prev[k+1].lo*rm.lo)*c;
            Z z=(prev[k].hi*scale[k].hi+prev[k+1].hi*rm.hi)*c;
            next[k].lo=(w>>prec)/a;
            next[k].hi=1+(z>>prec)/a;
            assert(next[k].hi>=next[k].lo);
        }
        next.swap(prev);
        if(m<M) continue;
        int i=m-M;
        auto& v=input[i];
        v.resize(width);
        Z loss=0;
        for(int k=std::max(0,D-i);k<width;++k){
            v[k]=(std::abs(k-D)%2)?-prev[k].lo:prev[k].lo;
            loss+=prev[k].hi-prev[k].lo;
        }
        if(loss>err) err=loss;
    }

    // U L elimination. Each row starts anew from the original input.
    // Accumulate corrections as *exact* multiples of 1/u^2.
    vector<Row> rows(n);
    Z e0=0, e1=0;
    for(int i=n-1;i>=0;--i) {
        auto& v=input[i];
        auto& row=rows[i];
        for(auto& x:v) x<<=prec;
        Z rhs=u*u;
        for(int j=n-i;j<=d;++j) rhs-=v[D+j];
        Z error=0;
        for(int j=std::min(d,n-1-i);j>=1;--j) {
            const auto& src=rows[i+j];
            Z val=(v[D+j]+(u>>1))>>prec;  // u U_{i,i+j}
            error+=abs(v[D+j]-val*u);
            if(val==0) continue;
            submul(rhs,val,src.load);
            for(int l=0;l<(int)src.sub.size();++l) {
                int k=D+j-1-l;
                assert(k>=0 && k>=D-i && k<D+j);
                submul(v[k],val,src.sub[l]);
            }
        }
        Z pivot=(v[D]+(u>>1))>>prec;
        assert(pivot>0);
        error+=abs(v[D]-pivot*u);
        row.load=floor_div(rhs+pivot/2,pivot);
        assert(row.load>0);
        Z loss=abs(rhs-pivot*row.load);
        if(loss>e1) e1=loss;
        for(int j=1;j<=std::min(i,D);++j) {
            const auto& y=v[D-j];
            Z x=floor_div(y+pivot/2,pivot);
            error+=abs(y-pivot*x);
            row.sub.push_back(x);
        }
        while(!row.sub.empty() && row.sub.back()==0) row.sub.pop_back();
        row.sub.shrink_to_fit();
        if(error>e0) e0=error;
        vector<Z>().swap(v);
    }

    // Left auxiliary triangular combinations for all trailing systems.
    vector<Z> bound(n);
    Z vmax=u, vlast=u;
    const int b=d/2+14;
    for(int i=0;i<n;++i) {
        vector<Z> acc(D+b);
        Z t=0;for(auto& x:rows[i].sub) t+=abs(x);
        int len=t*3<=2*u?1:(t<=2*u?6:b);
        Z w=0;
        for(int k=0;k<std::min(i+1,len);++k){
            const auto& rw=rows[i-k];
            Z h=k==0?u:Z(((-acc[k])+(u>>1))>>prec);
            if(h==0) continue;
            w+=abs(h)*rw.load;
            addmul(acc[k],h,u);
            for(int l=0;l<(int)rw.sub.size();++l)
                addmul(acc[k+l+1],h,rw.sub[l]);
        }
        assert(acc[0]==u*u);
        w<<=prec;
        for(int k=1;k<=std::min(i,D+b-1);++k)
            w+=abs(acc[k])*bound[i-k];
        bound[i]=1+(w>>(2*prec));
        if(vmax<bound[i]) vmax=bound[i];
        if(i>=n-D && vlast<bound[i]) vlast=bound[i];
    }
    const Z residual=(err*u+e0)*vmax+e1*u;
    assert(8*residual<u*u*u);
    // The two infinite ranges. Evaluate the first two terms exactly.
    assert(D>=3*a && N-D>=M && (N+1)*a>(a+D)*(a+D));
    auto omitted=[&](int h)->Q{
        return powq(1+Q(h)/a,M+h+1)/powq(r,h*(M+1)+h*(h-1)/2);
    };
    const Q q=omitted(D+1);
    assert(2*omitted(D+2)<q && 32*q*vmax<u);

    auto diag=[&](int h)->Q{
        return powq(1-Q(h)/a,N+1)*powq(r,h*(N+1)+h*(h-1)/2);
    };
    Q pos=diag(1), neg=diag(-1);
    assert(12*diag(2)<pos && 12*diag(-2)<neg);
    assert(1-a*powq(1-Q(1,a),N+1)-Q(1,16)>Q(12,11)*(pos+neg*vlast/u));
    std::cout << "d=" << d << " N=" << N << " grid=" << prec << " Vexp=" <<
       bits(vmax)-prec << " residual_exp=" << bits(residual)-3*prec << "\n" << std::flush;
}
int main(int argc,char** argv){
    if(argc==1) for(int d=1;d<=64;++d) verify(d);
    else for(int k=1;k<argc;++k) verify(std::atoi(argv[k]));
}
