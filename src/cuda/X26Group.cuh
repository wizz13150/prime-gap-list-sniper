#pragma once
#include "X26Square.cuh"
// Wide square in radix B = 2^(32*L). A lane handles columns k and k+T.
// Each cross pair i<j occurs once, followed by a factor two. A lane owns
// its diagonal separately. Low and high columns have complementary loads.
namespace x26 {
#define X26G __device__ __forceinline__
template<int L> struct PairSum { W a[2*L+1]; };
template<int L> struct Parts { PairSum<L> lo,hi;W diag[2*L]; };

template<int L> X26G void add_product(W* s,const W* x,const W* y){
    W overflow=0;
    #pragma unroll
    for(int i=0;i<L;++i){
        W c=0;
        #pragma unroll
        for(int j=0;j<L;++j){
            const D t=D(x[i])*y[j]+s[i+j]+c;s[i+j]=W(t);c=W(t>>32);
        }
        const D last=D(s[i+L])+c+overflow;
        s[i+L]=W(last);overflow=W(last>>32);
    }
    s[2*L]+=overflow;
}
template<int L,int T,class Access>
X26G void columns(Parts<L>& p,const W* x,W lane,const Access& access){
    static_assert(T==4||T==8||T==16||T==32,"subwarp");
    #pragma unroll
    for(int j=0;j<=2*L;++j){p.lo.a[j]=0;p.hi.a[j]=0;}
    const W split=lane>>1;
    #pragma unroll 1
    for(W d=0;d<T/2;++d){
        const W i=(split-d)&(T-1),j=((lane+1)>>1)+d;
        W a[L],b[L];
        #pragma unroll
        for(int v=0;v<L;++v){
            a[v]=access.input(x[v],i,v);
            b[v]=access.input(x[v],j,v);
            if(i==j)b[v]=0; // handled below by the local diagonal
        }
        add_product<L>(p.hi.a,a,b);
        // Before the wrap, i+j=lane. After it, i+j=lane+T.
        if(d==split){
            #pragma unroll
            for(int v=0;v<=2*L;++v){p.lo.a[v]=p.hi.a[v];p.hi.a[v]=0;}
        }
    }
    squared<L>(p.diag,x);
}
// Isolate the last inter-lane carry. An extra word of an off-diagonal
// sum is smaller than T. Each assembled word therefore fits in 64 bits.
template<int L,int T,class Access>
X26G void assemble(W* lo,W* hi,W& cl,W& ch,const Parts<L>& p,W lane,const Access& a){
    const W prev=(lane-1)&(T-1),back=(lane-2)&(T-1);
    const W el=a.part(p.lo.a[2*L],back,0,2*L);
    const W eh=a.part(p.hi.a[2*L],back,1,2*L);
    cl=lane>=2?2*el:0;ch=lane>=2?2*eh:2*el;
    #pragma unroll
    for(int v=0;v<L;++v){
        W left=a.part(p.lo.a[L+v],prev,0,L+v);
        W right=a.part(p.hi.a[L+v],prev,1,L+v);
        W dl=a.part(p.diag[v],lane/2,2,v);
        W ul=a.part(p.diag[v+L],lane/2,2,v+L);
        W dh=a.part(p.diag[v],lane/2+T/2,2,v);
        W uh=a.part(p.diag[v+L],lane/2+T/2,2,v+L);
        D u=2*(D(p.lo.a[v])+(lane?left:0))+(lane&1?ul:dl)+cl;
        D w=2*(D(p.hi.a[v])+(lane?right:left))+(lane&1?uh:dh)+ch;
        lo[v]=W(u);hi[v]=W(w);cl=W(u>>32);ch=W(w>>32);
    }
}
#ifndef X26_GROUP_CPU
template<int T> struct Exchange {
    W mask;
    X26G W input(W v,W from,int)const{return __shfl_sync(mask,v,from,T);}
    X26G W part(W v,W from,int,int)const{return __shfl_sync(mask,v,from,T);}
};
template<class Env>
X26G void grouped(Env& e,typename Env::cgbn_t& x,const typename Env::cgbn_t& n,W inverse){
    constexpr int L=Env::LIMBS,T=Env::TPI;
    static_assert(L>=2&&L<=18&&Env::BITS==32*L*T,"exact lanes");
    W lane=threadIdx.x&(T-1);
    W mask=(0xffffffffu>>(32-T))<<((threadIdx.x&31u)-lane);
    Exchange<T> a{mask};
    Parts<L> p;
    columns<L,T>(p,x._limbs,lane,a);
    typename Env::cgbn_wide_t sq;
    W cl,ch;
    assemble<L,T>(sq._low._limbs,sq._high._limbs,cl,ch,p,lane,a);
    W prev=(lane-1)&(T-1);
    W left=a.input(cl,prev,0),right=a.input(ch,prev,0);
    typename Env::cgbn_t fix{};
    fix._limbs[0]=lane?left:0;
    int carry=cgbn_add(e,sq._low,sq._low,fix);
    fix._limbs[0]=lane?right:left+W(carry);
    cgbn_add(e,sq._high,sq._high,fix);
    cgbn_mont_reduce_wide(e,x,sq,n,inverse);
}
#endif
#undef X26G
} // namespace x26
