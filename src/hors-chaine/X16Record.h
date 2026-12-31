#pragma once
#include "AstraPrimeTable.h"
#include "X16Rings.h"
#include <array>
#include <chrono>
#include <fstream>
#include <string>
#include <sstream>
#include <algorithm>
#include <numeric>
#include <iostream>
#include <iomanip>
#include <cmath>
#include <utility>
#include <limits>
#include <vector>
#include <stdexcept>
#include <cstring>
#include <cstdint>
namespace x16 {
using U=uint32_t;
using L=uint64_t;
using Time=std::chrono::steady_clock;
inline double ms(Time::time_point t){return std::chrono::duration<double,std::milli>(Time::now()-t).count();}
inline void require(bool b,const char* why){if(!b)throw std::runtime_error(why);}
inline std::string trim(std::string v){
    auto i=v.find_first_not_of(" \t\r\n");
    return i==std::string::npos?"":v.substr(i,v.find_last_not_of(" \t\r\n")-i+1);
}
inline bool decimal(const std::string& v){
    return !v.empty() && v.find_first_not_of("0123456789")==std::string::npos;
}
inline L integer(const std::string& x,L lo,L hi){
    require(decimal(x)&&x.size()<=20,"invalid unsigned integer");
    L t=std::stoull(x);
    require(t>=lo&&t<=hi,"outside numeric range");
    return t;
}
inline mpz_class as_mpz(L r){
    mpz_class a;mpz_import(a.get_mpz_t(),1,1,sizeof(r),0,0,&r);return a;
}
inline void pack(const mpz_class& a,U* p,U nw){
    require(a>=0&&mpz_sizeinbase(a.get_mpz_t(),2)<=size_t(nw)*32u,"word overflow");
    std::fill_n(p,nw,0u);
    size_t written=0;mpz_export(p,&written,-1,4,0,0,a.get_mpz_t());require(written<=nw,"word count");
}
inline U count_primes(U depth){
    switch(depth){case 100000u:return 9592; case 1000000u:return 78498;
        case 10000000u:return 664579;case 100000000u:return 5761455;case 1000000000u:return 50847534;
        default:throw std::invalid_argument("depth must be 100000, 1000000, 10000000, 100000000 or 1000000000");}
}
struct Geometry {
    bool native_small=false;
    U k=0,width=0,ranks=0,parity=0,shift=0,live_bits=0,bits=0,stride=0;
    mpz_class offset,step,base,limit;
    std::vector<U> dx,lut;
    U extent()const{return width+parity;}
    mpz_class row(L r)const{return base+step*as_mpz(r);}
    void bounds(L start,U rows)const{
        require(rows>0&&rows<=1048576u&&start<=UINT64_MAX-(rows-1u),"row overflow");
        require(row(start+rows-1)+parity+width<=limit,"window crosses full input prefix");
    }
    void parse(std::istream& f,U sh,const mpz_class& full,U head=256){
        require(sh>=256&&sh<=16383&&head>=1&&head<=256&&sh+head>=512&&sh+head<=16384,"offline width 512..16384");
        require(full>0&&mpz_sizeinbase(full.get_mpz_t(),2)==head,"offline integer head width");
        shift=sh;live_bits=sh+head;
        bits=(std::max)(native_small?512u:1024u,((live_bits+255u)/256u)*256u); // DLL pitch only. Arithmetic uses the actual input.
        std::string s;
        auto get=[&](){require(bool(std::getline(f,s))&&s.size()<=5500,"CRT line");return trim(s);};
        require(get()=="|== ChineseSet ==|","CRT signature");
        auto field=[&](const std::string& name){
            const auto v=get();require(v.rfind(name+":",0)==0,"CRT key");
            const auto num=trim(v.substr(name.size()+1));require(decimal(num),"CRT decimal");return num;
        };
        // A primorial with shift factors would already exceed the available space.
        k=U(integer(field("n_primes"),2,shift));
        width=U(integer(field("size"),3,1048576u));
        ranks=U(integer(field("n_candidates"),1,(width+1u)/2));
        auto val=field("offset");
        require(val.size()<=5000&&offset.set_str(val,10)==0,"CRT offset");
        while(std::getline(f,s))require(trim(s).empty(),"unexpected CRT data");
        require(f.eof(),"CRT read failure");
        const auto ps=astra_prime_table(k);
        step=1;
        for(auto p:ps)step*=p;
        const mpz_class space=mpz_class(1)<<shift;
        require(step<space&&offset>=0&&offset<step,"CRT modulus or offset");
        parity=mpz_odd_p(offset.get_mpz_t())?1u:0u;
        const mpz_class bottom=full<<shift;limit=bottom+space;
        base=((bottom+step-1)/step)*step+offset-parity;
        require(base>=bottom&&mpz_even_p(base.get_mpz_t()),"base parity");
        bounds(0,1);
        // File coordinates [0,width) are preserved even when offset is odd.
        // On the lattice they become [parity,width+parity), with odd x only.
        const U span=extent();
        std::vector<uint8_t> live(span,1);
        for(U p:ps){
            const U a=U(mpz_fdiv_ui(base.get_mpz_t(),p));
            for(L x=a?p-a:0;x<span;x+=p)live[size_t(x)]=0;
        }
        dx.clear();lut.assign(span,UINT32_MAX);
        for(U x=parity;x<span;++x)if(live[x]){
            require(x&1u,"even candidate");lut[x]=U(dx.size());dx.push_back(x-parity);
        }
        require(dx.size()==ranks,"CRT candidate recount failed");
        stride=(ranks+31u)/32u;
    }
    void open(const std::string& name,U shift_value,const std::string& prefix,U head=256){
        require(prefix.size()==size_t((head+3)/4)&&prefix.find_first_not_of("0123456789abcdefABCDEF")==std::string::npos,"wrong number of hex digits");
        std::ifstream in(name,std::ios::binary|std::ios::ate);
        require(in.good()&&in.tellg()>0&&in.tellg()<16384,"missing or oversized CRT metadata");
        in.seekg(0);parse(in,shift_value,mpz_class(prefix,16),head);
    }
    std::vector<U> survivors(const U* bits)const{
        std::vector<U> v;v.reserve(ranks/2u+1u);
        for(U j=0;j<stride;j++){
            U z=~bits[j];
            while(z){
                const U i=32*j+U(__builtin_ctz(z));z&=z-1;
                if(i<ranks)v.push_back(dx[i]);
            }
        }
        return v;
    }
};
struct Quality {
    double prob=0,tests=0;U live=0;
};
// Default to the exact CRT locations outside each edge when wings() is called.
// The ablation uses a geometric tail on integer
// distances. Left includes the center. Right starts one position later.
struct Model {
    U mid,right,goal;int64_t lock;
    double u,q,inv_ln,tail_hit;
    std::vector<double> powers,wingA,wingB;
    double wingPair=1.;
    void wings(const Geometry& g,double log_p){
        const auto ps=astra_prime_table(g.k);
        double density=1.;
        for(U p:ps)density*=1.-1./p;
        const double hit=1./(log_p*density);
        require(hit>0&&hit<1&&g.width/2==mid,"CRT exterior risk");
        auto build=[&](bool isLeft,U edge,std::vector<double>& tail){
            const U cap=goal>edge?goal-edge:1;
            tail.assign(size_t(cap)+1,1.);
            std::vector<uint8_t> good(cap,1u);
            // Distance beyond the observed side starts at 1.
            for(U p:ps){
                U start=U(mpz_fdiv_ui(g.offset.get_mpz_t(),p));
                if(!isLeft)start=(p-(start+(g.width-1)%p)%p)%p;
                for(U j=start?start:p;j<cap;j+=p)good[j]=0;
            }
            for(U j=1;j<cap;++j)tail[j+1]=tail[j]*(good[j]?1.-hit:1.);
        };
        build(true,mid,wingA);build(false,right,wingB);
        const int64_t d=int64_t(goal)-mid-right;
        if(d>2){
            wingPair=wingA.at(size_t(d-1));
            for(int64_t j=1;j<d-1;j++)
                wingPair+=(wingA[size_t(j)]-wingA[size_t(j+1)])*wingB.at(size_t(d-j));
        }
    }
    double side(bool isLeft,int64_t need)const{
        const auto& data=isLeft?wingA:wingB;
        if(need<=1)return 1.;
        return data.empty()?one(need):data.at(size_t(need));
    }
    Model(U width,U ranks,double log_p,L depth,double merit,int64_t locked)
        :mid(width/2),right(width-1-mid),goal(U(std::floor(merit*log_p))+1u),lock(locked),
         u(1.781072417990198*std::log(double(depth))/log_p),q(1-u),inv_ln(1/log_p),tail_hit(-std::expm1(-inv_ln)){
        require(u>0&&u<1&&goal>0,"bad probability");
        powers.resize(size_t(ranks)+1,1.);
        for(size_t j=1;j<powers.size();++j)powers[j]=powers[j-1]*q;
    }
    double one(int64_t at_least)const{
        return at_least<=1?1.:std::exp(-double(at_least-1)*inv_ln);
    }
    double both(int64_t threshold)const{
        if(threshold<=2)return 1.;
        const double d=double(threshold-2);
        return std::exp(-d*inv_ln)*(1.+tail_hit*d);
    }
    Quality score(const std::vector<U>& v)const{
        U pre=0;
        std::vector<U> a,b;
        for(U x:v){
            const U dist=x<=mid?mid-x:x-mid;
            if(int64_t(dist)<=lock)++pre;
            else if(x<=mid)a.push_back(dist);else b.push_back(dist);
        }
        return score_parts(a,b,pre);
    }
    Quality score_parts(std::vector<U>& a,const std::vector<U>& b,U pre)const{
        std::reverse(a.begin(),a.end());
        // For each possible nearest left prime, charge the exact number
        // of right survivors closer than the required right distance.
        size_t j=b.size();double p=0;
        for(size_t i=0;i<a.size();i++){
            int64_t need=int64_t(goal)-a[i];
            while(j&&b[j-1]>=need)--j;
            p+=u*powers[i+j]*side(false,need-right);
        }
        // The entire left side is empty. Enumerate the nearest right
        // prime and then count the two geometric tails once.
        for(size_t i=0;i<b.size();++i)
            p+=u*powers[a.size()+i]*side(true,int64_t(goal)-b[i]-mid);
        p+=powers[a.size()+b.size()]*(wingA.empty()?both(int64_t(goal)-mid-right):wingPair);
        // Expected scalar cost until a hit, plus closure after rescue.
        // After the inner exclusion the two sides stop independently.
        const double z=powers[pre];
        const double tests=((1.-z)+z*(2.-powers[a.size()]-powers[b.size()]))/u;
        return {p*z,(std::max)(tests,1.),U(a.size()+b.size()+pre)};
    }
};
struct Ranked {U row;Quality quality;double key;};
// Include inside x16 after struct Ranked. No CUDA, SIMD, nonstandard ISA or dependencies.
// Estimate the log(P / tests) change when a CRT rank becomes composite.
// Differentiate each term of Model::score at the mean CRT survival density.
struct X22Weighted {
    std::vector<std::array<float,256>> lut;
    explicit X22Weighted(const Geometry& g,const Model& m) : lut(4u*g.stride){
        const U K=g.ranks;
        require(g.dx.size()==K && m.mid==g.width/2 && m.lock>=-1,"weights geometry");
        double hit=m.inv_ln;
        for(U p:astra_prime_table(g.k))hit/=(1.-1./p);
        require(hit>0.&&hit<1.,"weights hit");
        const double q=1.-hit;
        std::vector<double> power(K+1,1.),diff(K+1),own(K);
        for(U i=1;i<=K;++i)power[i]=power[i-1]*q;
        const auto first=[&](int64_t x){return U(std::lower_bound(g.dx.begin(),g.dx.end(),x)-g.dx.begin());};
        const U a=first(int64_t(m.mid)-(std::max)(m.lock,int64_t(0)));
        const U b=first(int64_t(m.mid)+(std::max)(m.lock,int64_t(0))+1);
        // dx has no center for libre-N. Preserve a midpoint if rescue=1 on older profiles.
        const U left=(m.lock<0)?first(int64_t(m.mid)+1):a;
        double total=0.;
        auto add=[&](U lo,U end,double term){
            diff[lo]+=term;diff[end]-=term;total+=term;
        };
        for(U i=0;i<left;++i){
            const int64_t need=int64_t(m.goal)-int64_t(m.mid)+g.dx[i];
            const U end=(std::max)(b,first(int64_t(m.mid)+need));
            own[i]=hit*power[end-i-1]*m.side(false,need-m.right);
            add(i+1,end,own[i]);
        }
        for(U i=b;i<K;++i){
            own[i]=hit*power[i]*m.side(true,int64_t(m.goal)-g.dx[i]);
            add(0,i,own[i]);
        }
        add(0,K,power[K]*(m.wingA.empty()?m.both(int64_t(m.goal)-m.mid-m.right):m.wingPair));
        require(total>0&&std::isfinite(total),"weights probability");
        const double z=power[b-left],za=power[b],zb=power[K-left],den=1.+z-za-zb;
        std::vector<float> weight(4*8*g.stride);
        double cumulative=0;
        for(U i=0;i<K;++i){
            cumulative+=diff[i];
            const double cost=(den>m.u)?((i<b?za:0.)+(i>=left?zb:0.)-(i>=left&&i<b?z:0.))/den:0.;
            weight[i]=float((cumulative-q/hit*own[i])/total+cost);
        }
        for(size_t j=0;j<lut.size();++j){
            auto& row=lut[j];
            row[0]=0;
            for(U bit=0;bit<8;++bit)for(U x=0;x<(1u<<bit);++x)
                row[x+(1u<<bit)]=row[x]+weight[j*8+bit];
        }
    }
    double operator()(const U* plane)const{
        double a=0,b=0,c=0,d=0;
        for(size_t j=0;j<lut.size();j+=4){
            const U v=plane[j/4];
            a+=lut[j][v&255];b+=lut[j+1][(v>>8)&255];
            c+=lut[j+2][(v>>16)&255];d+=lut[j+3][v>>24];
        }
        return (a+b)+(c+d);
    }
};
// Batch the work queue and reuse the per-thread distance vectors.
template<class Plane> inline std::vector<Ranked> rank(const Geometry& g,const Model& model,const Plane& plane,U n,U ppm,bool raw,U workers,U prefilter=1){
    require(n&&ppm>=1953&&ppm<=1000000&&workers>=1&&workers<=64&&plane.size()==size_t(n)*g.stride&&prefilter>=1&&prefilter<=32,"ranking domain");
    std::vector<Ranked> a(n);
    const auto better=[](const Ranked& x,const Ranked& y){
        return x.key>y.key||(x.key==y.key&&x.row<y.row);
    };
    const size_t count=(L(ppm)*n+999999)/1000000;
    const bool coarse=prefilter>1&&!raw;
    if(coarse){
        const X22Weighted cheap(g,model);
        x16rings::detail::parallel((size_t(n)+255)/256,workers,[&](size_t block){
            const size_t end=(std::min)(size_t(n),256*(block+1));
            for(size_t i=256*block;i<end;++i){
                const U* p=plane.data()+i*g.stride;
                a[i]={U(i),{},cheap(p)};
            }
        });
        const size_t keep=(std::max)(count,(size_t(n)+prefilter-1)/prefilter);
        if(keep<n){std::nth_element(a.begin(),a.begin()+keep,a.end(),better);a.resize(keep);}
    }
    x16rings::detail::parallel((a.size()+63)/64,workers,[&](size_t block){
        thread_local std::vector<U> left,right;
        const size_t end=(std::min)(a.size(),64*(block+1));
        for(size_t i=64*block;i<end;++i){
            const U row=coarse?a[i].row:U(i);
            const U* ptr=plane.data()+size_t(row)*g.stride;
            U pre=0;
            left.clear();right.clear();
            for(U j=0;j<g.stride;++j){
                U bits=~ptr[j];
                while(bits){
                    const U r=j*32+U(__builtin_ctz(bits));bits&=bits-1;
                    if(r>=g.ranks)break;
                    const U x=g.dx[r],dist=x<=model.mid?model.mid-x:x-model.mid;
                    if(int64_t(dist)<=model.lock)++pre;
                    else if(x<=model.mid)left.push_back(dist);
                    else right.push_back(dist);
                }
            }
            const auto q=model.score_parts(left,right,pre);
            require(std::isfinite(q.prob)&&q.prob>=0&&q.prob<=1.0000001,"nonfinite estimate");
            a[i]={row,q,raw?-double(q.live):q.prob/q.tests};
        }
    });
    if(count<a.size())std::nth_element(a.begin(),a.begin()+count,a.end(),better);
    a.resize(count);std::sort(a.begin(),a.end(),better);return a;
}
} // namespace x16
