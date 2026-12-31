#pragma once
#ifndef NOMINMAX
#define NOMINMAX
#endif
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#include <windows.h>
#include <future>
#include <array>
#include <memory>
#include <vector>
#include <cstring>
#include <chrono>
#include <cstdint>
#include <string>
#include <stdexcept>
#include <algorithm>
#include <gmpxx.h>
// The optional extension keeps the X16 plane format. After mark() and
// the T16 audit, call apply() once before handing the plane to the ranker.
namespace x18depth {
using U=uint32_t;
using L=uint64_t;
inline void check(bool b,const char* why){if(!b)throw std::runtime_error(why);}
inline std::vector<U> digits(const mpz_class& v,U n){
    check(v>=0&&mpz_sizeinbase(v.get_mpz_t(),2)<=size_t(n)*30,"x18 digit width");
    std::vector<U> out(n);size_t written=0;
    mpz_export(out.data(),&written,-1,4,0,2,v.get_mpz_t());
    return out;
}
class Extra {
    HMODULE h=nullptr;
    void* plan=nullptr;
    using Init=int(*)(void**,const U*,const U*,U,const U*,U,U,U);
    using Run=int(*)(void*,L,U,U*);
    using Free=int(*)(void*);
    Run run=nullptr;
    Free release=nullptr;
    U stride=0,width=0,rmax=0,nw=0;
    std::vector<U> lut;
    mpz_class base,step;
    template<class T> void get(T& f,const char* key){
        auto ptr=GetProcAddress(h,key);
        static_assert(sizeof(ptr)==sizeof(f),"Win64 function pointer");
        check(ptr!=nullptr,key);std::memcpy(&f,&ptr,sizeof(ptr));
    }
    // Independent audit. Direct divisibility of the first/last rows by
    // every prime in the extension. No device axes, arithmetic or seed.
    // Permit a short interval only to the standalone CPU unit harness.
    std::vector<U> expected(L start,U rows,const std::vector<U>& plane,L top)const{
        const U probes=rows>1?2:1;
        std::array<std::vector<U>,2> input;
        std::vector<U> result(size_t(probes)*stride);
        for(U j=0;j<probes;j++){
            L id=start+(j?rows-1:0);
            mpz_class index;mpz_import(index.get_mpz_t(),1,1,8,0,0,&id);
            input[j]=digits(base+step*index,nw);
            std::copy_n(plane.data()+size_t(j?rows-1:0)*stride,stride,result.data()+j*stride);
        }
        constexpr U threads=4;
        std::vector<U> divisors;
        std::array<std::future<std::pair<L,std::vector<U>>>,threads> workers;
        for(U q=2;q<=100000;++q){
            bool good=true;
            for(U p:divisors){if(L(p)*p>q)break;if(q%p==0){good=false;break;}}
            if(good)divisors.push_back(q);
        }
        for(U k=0;k<threads;k++)workers[k]=std::async(std::launch::async,[&,k](){
            constexpr L cap=1048576;
            std::vector<uint8_t> good(cap);
            std::vector<U> bits(result.size());
            L count=0;
            for(L x=1000000001ull+cap*k;x<=top;x+=threads*cap){
                L y=(std::min)(x+cap,top+1);
                std::fill(good.begin(),good.end(),1);
                for(L p:divisors){
                    if(p*p>=y)break;
                    for(L t=(std::max)(p*p,(x+p-1)/p*p);t<y;t+=p)good[t-x]=0;
                }
                for(L q=x;q<y;++q)if(good[q-x]){
                    ++count;
                    for(U j=0;j<probes;++j){
                        L v=0;
                        for(auto a=input[j].rbegin();a!=input[j].rend();++a)v=((v<<30)|*a)%q;
                        const L pos=v?q-v:0;
                        if(pos<width&&lut[pos]!=UINT32_MAX){
                            U rank=lut[pos];
                            bits[size_t(j)*stride+(rank>>5)]|=1u<<(rank&31);
                        }
                    }
                }
            }
            return std::make_pair(count,std::move(bits));
        });
        L count=0;
        for(auto& f:workers){
            auto pair=f.get();count+=pair.first;
            for(size_t j=0;j<result.size();++j)result[j]|=pair.second[j];
        }
        check(top!=10000000000ull||count==404204977,"x18 independent prime count");
        return result;
    }
    template<class G> void shape(const G& g,U rows){
        nw=(g.bits+29)/30;stride=g.stride;width=g.extent();rmax=rows;lut=g.lut;base=g.base;step=g.step;
        check(rows>=1&&rows<=1048576&&width<=2097152&&nw<=154&&nw>0&&stride&&lut.size()==width,"x18 geometry");
    }
public:
    Extra()=default;
    Extra(const Extra&)=delete;
    Extra& operator=(const Extra&)=delete;
    template<class G> void init(const G& g,U rows){
        check(!h&&!plan,"x18 already active");
        shape(g,rows);
        const auto b=digits(base,nw),s=digits(step,nw);
        std::wstring name(32768,L'\0');
        auto n=GetModuleFileNameW(nullptr,name.data(),DWORD(name.size()));
        check(n&&n<name.size(),"x18 module path");
        name.resize(n);
        name.resize(name.find_last_of(L"\\/")+1u);name+=L"x18-sieve.dll";
        h=LoadLibraryExW(name.c_str(),nullptr,LOAD_WITH_ALTERED_SEARCH_PATH);
        check(h!=nullptr,"missing x18-sieve.dll beside the host");
        try{
            Init create=nullptr;
            get(create,"x18_top_create");get(run,"x18_top_run");get(release,"x18_top_destroy");
            int error=create(&plan,b.data(),s.data(),nw,lut.data(),width,stride,rows);
            if(error||!plan)throw std::runtime_error("x18_top_create code "+std::to_string(error));
        }catch(...){close();throw;}
    }
    double apply(L start,U rows,std::vector<U>& plane,bool audit){
        if(!plan)return 0.;
        check(rows&&rows<=rmax&&start<=UINT64_MAX-(rows-1)&&plane.size()==size_t(rows)*stride,"x18 range");
        std::vector<U> ref;
        if(audit)ref=expected(start,rows,plane,10000000000ull);
        auto then=std::chrono::steady_clock::now();
        check(!run(plan,start,rows,plane.data()),"x18 top-up kernel, copy or sync failed");
        const auto elapsed=std::chrono::duration<double,std::milli>(std::chrono::steady_clock::now()-then).count();
        if(audit){
            check(std::equal(ref.begin(),ref.begin()+stride,plane.begin()),"x18 first row mismatch");
            if(rows>1)check(std::equal(ref.begin()+stride,ref.end(),plane.end()-stride),"x18 last row mismatch");
        }
        return elapsed;
    }
    int close(){
        int bad=0;
        if(plan){bad=release(plan);plan=nullptr;}
        if(h){if(!FreeLibrary(h))bad=1;h=nullptr;}
        return bad;
    }
    ~Extra(){close();}
#ifdef X18_TOP_SELFTEST
    template<class G> std::vector<U> verify_shape(const G& g,U rows,L start,const std::vector<U>& plane,L top){
        shape(g,rows);return expected(start,rows,plane,top);
    }
#endif
};
}
