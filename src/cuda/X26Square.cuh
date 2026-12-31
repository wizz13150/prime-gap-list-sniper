#pragma once
// T26. Independent base-2 Euler-Jacobi screen. Word order is little endian.
// Compiled verbatim in the portable arithmetic test.
namespace x26 {
using W=uint32_t;
using D=uint64_t;
#define X26F __device__ __forceinline__
template<int N> struct Words { W v[N]; };
template<int N> X26F void sub(W* a,const W* b) {
    W borrow=0;
    #pragma unroll
    for(int j=0;j<N;++j){
        D v=D(a[j])-b[j]-borrow;
        a[j]=W(v);borrow=W(v>>63);
    }
}
template<int N> X26F void normalize(W* a,const W* n,W top) {
    W borrow=0;
    #pragma unroll
    for(int j=0;j<N;++j)borrow=W((D(a[j])-n[j]-borrow)>>63);
    if(top||!borrow)sub<N>(a,n);
}
// Carry of row i falls in an untouched word. For each term,
// (B-1)^2 + 2(B-1) = B^2-1 fits exactly in a double word.
template<int N,int I> X26F void triangle(W* t,const W* x){
    W c=0;
    #pragma unroll
    for(int j=I+1;j<N;++j){
        const D v=D(x[I])*x[j]+t[I+j]+c;
        t[I+j]=W(v);c=W(v>>32);
    }
    t[I+N]=c;
    if constexpr(I+2<N)triangle<N,I+1>(t,x);
}
template<int N> X26F void squared(W* t,const W* x){
    #pragma unroll
    for(int j=0;j<2*N;++j)t[j]=0;
    if constexpr(N>1)triangle<N,0>(t,x);
    W c=0;
    #pragma unroll
    for(int i=0;i<N;++i){
        D d=D(x[i])*x[i];
        D a=2ull*t[2*i]+W(d)+c;
        D b=2ull*t[2*i+1]+W(d>>32)+(a>>32);
        t[2*i]=W(a);t[2*i+1]=W(b);c=W(b>>32);
    }
}
template<int N,int I> X26F W red_row(W* t,const W* n,W inv,W overflow){
    const W q=t[I]*inv;
    W c=0;
    #pragma unroll
    for(int j=0;j<N;++j){
        D v=D(q)*n[j]+t[I+j]+c;
        t[I+j]=W(v);c=W(v>>32);
    }
    D v=D(t[I+N])+c+overflow;
    t[I+N]=W(v);
    if constexpr(I+1<N)return red_row<N,I+1>(t,n,inv,W(v>>32));
    else return W(v>>32);
}
template<int N> X26F void reduce(W* out,W* t,const W* n,W inv,bool full){
    W carry=red_row<N,0>(t,n,inv,0);
    #pragma unroll
    for(int j=0;j<N;++j)out[j]=t[N+j];
    if(full){if(carry)sub<N>(out,n);}
    else normalize<N>(out,n,carry);
}
template<int N> X26F void twice(W* x,const W* n){
    W c=0;
    #pragma unroll
    for(int i=0;i<N;++i){ W a=x[i];x[i]=(a<<1)|c;c=a>>31; }
    normalize<N>(x,n,c);
}
template<int N> X26F D reciprocal(const W* n){
    const D top=(D(n[N-1])<<3)|(n[N-2]>>29);
    D h=~D(0)/top, r=~D(0)-h*top;
    #pragma unroll
    for(int i=0;i<3;++i){r=2*r+1;h=2*h+(r>=top);if(r>=top)r-=top;}
    return h+1;
}
template<int N> X26F void times_power(W* x,const W* n,W k,D recip){
    if(k==0)return;
    const D head=(D(x[N-1])<<32)|x[N-2];
    D qhat=__umul64hi((head>>(32-k))+1,recip);
    const W q=qhat>0xffffffffull?0xffffffffu:W(qhat);
    W spill=0,c=0;
    #pragma unroll
    for(int j=0;j<N;++j){
        const W a=x[j],y=(a<<k)|spill;
        spill=a>>(32-k);
        D v=D(n[j])*q+c;
        x[j]=y-W(v);
        c=W(v>>32)+(y<W(v));
    }
    if(spill<c){
        W carry=0;
        #pragma unroll
        for(int i=0;i<N;++i){ D v=D(x[i])+n[i]+carry;x[i]=W(v);carry=W(v>>32); }
    }
}
template<int N> X26F bool screen(const W* src,W* residue=nullptr){
    Words<N> mod,val; W* n=mod.v;W* x=val.v;
    W inverse=1;
    #pragma unroll
    for(int j=0;j<N;++j){n[j]=src[j];x[j]=0;}
    #pragma unroll
    for(int j=0;j<5;++j)inverse*=2u-n[0]*inverse;
    inverse=0-inverse;
    W live=0;
    #pragma unroll
    for(int j=0;j<N;++j)if(n[j])live=W(32*(j+1))-__clz(n[j]);
    const bool full=live==32*N;
    D recip=0;
    if(full){sub<N>(x,n);recip=reciprocal<N>(n);}
    else{
        x[0]=1;
        #pragma unroll 1
        for(int j=0;j<32*N;++j)twice<N>(x,n);
    }
    W pos=((live-2)/5)*5;
    #pragma unroll 1
    for(;;){
        const W word=(pos+1)>>5,shift=(pos+1)&31;
        W k=src[word]>>shift;
        if(shift>27 && word+1<N)k|=src[word+1]<<(32-shift);
        k&=31;
        if(full)times_power<N>(x,n,k,recip);
        else {
            #pragma unroll 1
            for(W j=0;j<k;++j)twice<N>(x,n);
        }
        if(!pos)break;
        pos-=5;
        #pragma unroll 1
        for(W j=0;j<5;++j){
            W t[2*N];squared<N>(t,x);reduce<N>(x,t,n,inverse,full);
        }
    }
    // Compare in Montgomery space to R-n or 2n-R for full-width moduli.
    const W r=n[0]&7;
    const bool positive=r==1||r==7;
    if(full && !residue){
        normalize<N>(x,n,0);
        W different=0,c=positive?1:0;
        #pragma unroll
        for(int i=0;i<N;++i){
            D v=positive?D(~n[i])+c:D(n[i])*2+c;
            different|=x[i]^W(v);c=W(v>>32);
        }
        return !different;
    }
    W t[2*N];
    #pragma unroll
    for(int j=0;j<N;++j){t[j]=x[j];t[N+j]=0;}
    reduce<N>(x,t,n,inverse,false);
    W mismatch=0;
    #pragma unroll
    for(int j=0;j<N;++j){
        if(residue)residue[j]=x[j];
        mismatch|=x[j]^(positive?W(j==0):n[j]-W(j==0));
    }
    return !mismatch;
}
#undef X26F
} // namespace x26
