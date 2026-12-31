#pragma once
// T29. Single-instance base-two Euler-Jacobi screen, B=2^32.
// Sequentially commit a pair of square columns after each triangular row.
// No dynamic indexing into a local array, no table of powers.
namespace x29 {
using W=uint32_t;
using D=uint64_t;
#define X29F __device__ __forceinline__

// Mirror of a PTX stripe. Consecutive pairs of output words are disjoint.
// The actual device path below passes every carry inside a single asm block.
template<int P> X29F W stripe_cpu(W* t,W a,const W* b,W in){
    for(int i=0;i<2*P;i+=2){
        D p=D(a)*b[i];
        D l=D(t[i])+W(p)+in;
        D h=D(t[i+1])+(p>>32)+(l>>32);
        t[i]=W(l);t[i+1]=W(h);in=W(h>>32);
    }
    return in;
}
#include "X29Stripe.cuh"
template<int P,bool Begin=true> X29F W stripe(W* t,W a,const W* b,W in=0){
    if constexpr(P==0)return 0;
    else if constexpr(P==1)return stripe1<Begin>(t,a,b,in);
    else if constexpr(P==2)return stripe2<Begin>(t,a,b,in);
    else if constexpr(P==3)return stripe3<Begin>(t,a,b,in);
    else if constexpr(P==4)return stripe4<Begin>(t,a,b,in);
    else if constexpr(P==5)return stripe5<Begin>(t,a,b,in);
    else{
        const W carry=stripe5<Begin>(t,a,b,in);
        return stripe<P-5,false>(t+10,a,b+10,carry);
    }
}
// t[0:M] += a*b, t[M] gets the resulting high word. The total is
// at most B*(B^M-1) so the carry beyond t[M] is zero.
template<int M> X29F void row(W* t,W a,const W* b){
    t[M]=0;
    const W even=stripe<(M+1)/2>(t,a,b);
    if constexpr(!(M&1))t[M]=even;
    if constexpr(M>1){
        const W odd=stripe<M/2>(t+1,a,b+1);
        if constexpr(M&1)t[M]+=odd;
    }
}
// Only columns 2*i+1 and higher can be touched by triangular row i.
// Once it has been added, neither 2*i nor 2*i+1 can change again.
// The next two words are sealed by adding x_i^2 and the incoming carry
// after doubling the cross terms. No subsequent use of x_i is needed.
template<int N,int I> X29F void fold(W* t,const W* x,W carry){
    constexpr int L=2*I;
    const W a=x[I];
    if constexpr(I+1<N)row<N-I-1>(t+L+1,a,x+I+1);
    const D diag=D(a)*a+carry; // (B-1)^2+2 < B^2.
    const D lo=D(t[L])*2+W(diag);
    const D hi=D(t[L+1])*2+(diag>>32)+(lo>>32);
    t[L]=W(lo);t[L+1]=W(hi);
    if constexpr(I+1<N)fold<N,I+1>(t,x,W(hi>>32));
}
template<int N> X29F void square(W* t,const W* x){
    #pragma unroll
    for(int j=0;j<2*N;++j)t[j]=0;
    fold<N,0>(t,x,0);
}
template<int N> X29F void sub(W* a,const W* b){
    W c=0;
    #pragma unroll
    for(int i=0;i<N;++i){
        D v=D(a[i])-b[i]-c;a[i]=W(v);c=W(v>>63);
    }
}
template<int N,int I> X29F W cancel(W* t,const W* n,W inv,W overflow){
    const W q=t[I]*inv,above=t[I+N];
    row<N>(t+I,q,n);
    const D carry=D(t[I+N])+above+overflow;
    t[I+N]=W(carry);
    if constexpr(I+1<N)return cancel<N,I+1>(t,n,inv,W(carry>>32));
    else return W(carry>>32);
}
// For any 0<=T<R^2, REDC gives U < R+n. A single conditional
// subtraction of n on overflow keeps the redundant residue below R,
// including when its modulus has leading zero words.
template<int N> X29F void redc(W* x,W* t,const W* n,W inv){
    const W cy=cancel<N,0>(t,n,inv,0);
    #pragma unroll
    for(int j=0;j<N;++j)x[j]=t[N+j];
    if(cy)sub<N>(x,n);
}
// m=n*2^pad is normalized and m=0 mod n, unlike n itself when padded.
// W5 and initialization can operate modulo m. Montgomery cancellation
// still uses the original odd n. Static accesses cover 1273 as well as
// full-width input. Whole-word padding uses the external input pointer.
template<int I> X29F W aligned(const W* n,const W* src,W pad){
    W a=n[I],b=I?n[I?I-1:0]:0;
    if(pad>=32){
        const int j=I-int(pad>>5);
        a=j>=0?src[j]:0;b=j>0?src[j-1]:0;
    }
    const W sh=pad&31;
#if defined(__CUDA_ARCH__) && !defined(X29_CPU)
    W v;
    asm volatile("shf.l.wrap.b32 %0,%1,%2,%3;":"=r"(v):"r"(b),"r"(a),"r"(sh));
    return v;
#else
    return (a<<sh)|(sh?b>>(32-sh):0u);
#endif
}
template<int N,int I> X29F void seed(W* x,const W* n,const W* src,W pad,W cy){
    const D w=D(~aligned<I>(n,src,pad))+cy;
    x[I]=W(w);
    if constexpr(I+1<N)seed<N,I+1>(x,n,src,pad,W(w>>32));
}
template<int N,int I,bool Repair> X29F void adjust(W* x,const W* n,const W* src,W pad,W k,W q,W& spill,W& c){
    const W m=aligned<I>(n,src,pad);
    if constexpr(Repair){
        const D v=D(x[I])+m+c;x[I]=W(v);c=W(v>>32);
    }else{
        const W a=x[I],y=(a<<k)|spill;
        spill=a>>(32-k);
        const D v=D(m)*q+c;
        x[I]=y-W(v);c=W(v>>32)+(y<W(v));
    }
    if constexpr(I+1<N)adjust<N,I+1,Repair>(x,n,src,pad,k,q,spill,c);
}
template<int N> X29F D reciprocal(const W* n,const W* src,W pad){
    const D top=(D(aligned<N-1>(n,src,pad))<<3)|(aligned<N-2>(n,src,pad)>>29);
    D h=~D(0)/top,r=~D(0)-h*top;
    #pragma unroll
    for(int i=0;i<3;++i){r=2*r+1;h=2*h+(r>=top);if(r>=top)r-=top;}
    return h+1;
}
// Same W5 estimate as X26, on normalized m. One possible overestimate
// is repaired by adding m. k=0 must never produce a 32-bit shift.
template<int N> X29F void times(W* x,const W* n,const W* src,W pad,W k,D recip){
    if(!k)return;
    const D top=(D(x[N-1])<<32)|x[N-2];
    const D est=__umul64hi((top>>(32-k))+1,recip);
    const W q=est>0xffffffffull?0xffffffffu:W(est);
    W spill=0,c=0;
    adjust<N,0,false>(x,n,src,pad,k,q,spill,c);
    if(spill<c){c=0;adjust<N,0,true>(x,n,src,pad,0,0,spill,c);}
}
// One REDC body serves all squares and the final conversion to ordinary
// space. For conversion T=x<R, U=(T+q*n)/R<n+1 and U is integral.
// A positive input x may yield U=n only when x is a multiple of n.
// For odd n>=3 this cannot occur for a power of two.
template<int N> X29F bool screen(const W* src,W* residue=nullptr){
    W n[N],x[N],live=0;
    #pragma unroll
    for(int i=0;i<N;++i){n[i]=src[i];if(n[i])live=32*(i+1)-__clz(n[i]);}
    if(live<2 || !(n[0]&1))return false;
    W inv=1;
    #pragma unroll
    for(int i=0;i<5;++i)inv*=2u-n[0]*inv;
    inv=0-inv;
    const W pad=32*N-live;
    seed<N,0>(x,n,src,pad,1);
    const D recip=reciprocal<N>(n,src,pad);
    W pos=((live-2)/5)*5,remaining=0;
    #pragma unroll 1
    for(;;){
        if(!remaining){
            const W j=(pos+1)>>5,r=(pos+1)&31;
            W k=src[j]>>r;
            if(r>27 && j+1<N)k|=src[j+1]<<(32-r);
            times<N>(x,n,src,pad,k&31,recip);
            if(pos){pos-=5;remaining=5;}
        }
        W t[2*N];
        if(remaining)square<N>(t,x);
        else{
            #pragma unroll
            for(int j=0;j<N;++j){t[j]=x[j];t[N+j]=0;}
        }
        redc<N>(x,t,n,inv);
        if(!remaining)break;
        --remaining;
    }
    const W mod8=n[0]&7;
    const bool plus=mod8==1||mod8==7;
    W diff=0;
    #pragma unroll
    for(int i=0;i<N;++i){
        if(residue)residue[i]=x[i];
        diff|=x[i]^(plus?W(!i):n[i]-W(!i));
    }
    return !diff;
}
#undef X29F
} // namespace x29

