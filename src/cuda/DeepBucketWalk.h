#pragma once
#include <stdint.h>

// Exact hits for B + r*P + x, where B and P are even. Only odd x survive
// the CRT. y=(x-1)/2 halves the rectangle before the lattice is enumerated.
// This is the same integer code in the CPU oracle harness and the CUDA pass.
#ifdef __CUDACC__
#define HB_INLINE __device__ __forceinline__
#else
#define HB_INLINE inline
#endif
namespace horizon_bucket {
constexpr uint32_t tile_rows = 256u;
constexpr uint32_t prime_count = 50847534u; // pi(1000000000)
constexpr uint32_t limit = 1000000000u;

struct Basis { int32_t ux, uy, vx, vy; };
HB_INLINE int64_t floor_div(int64_t n, int64_t d) {
    return n >= 0 ? n/d : -1-((-1-n)/d);
}
HB_INLINE uint32_t half_mod(uint32_t n,uint32_t p) {
    return (n + ((n & 1u) ? p : 0u)) >> 1;
}

// Reduce the columns (1,-P/2) and (0,p) using nearest-integer division.
// For p <= 10^9 both vectors start with length <= p. Subtracting the
// nearest multiple never increases that length. Hence |2*dot+norm|<=3p^2,
// |det|<=p^2 and components fit int32_t. Projection numerators are bounded
// by p*(p+196608+5659), and reconstruction by 2*p*(p+202267)+p. These all
// fit int64_t. half_mod sees n<=p so its unsigned addition also fits.
static_assert(3ull*limit*limit < 9223372036854775807ull, "signed reduction");
HB_INLINE Basis make_basis(uint32_t p, uint32_t step) {
    int64_t x=1, y=-int64_t(half_mod(step,p)), u=0, v=p;
    for (;;) {
        int64_t norm=x*x+y*y, other=u*u+v*v;
        if (norm>other) {
            const int64_t a=x,b=y;
            x=u; y=v; u=a; v=b; norm=other;
        }
        const int64_t m=floor_div(2*(x*u+y*v)+norm,2*norm);
        if (!m) break;
        u-=m*x; v-=m*y;
    }
    if (x*v-y*u<0) { u=-u; v=-v; }
    return {int32_t(x),int32_t(y),int32_t(u),int32_t(v)};
}

// Project the closed row/half-offset rectangle onto the two integer axes.
// Each hit is visited exactly once even if p exceeds the area of the lot.
template<class Sink>
HB_INLINE void walk(uint32_t p, uint32_t base, uint32_t step, const Basis& axes,
                    uint32_t rows, uint32_t width, const uint32_t* lookup, Sink& sink) {
    if (!rows || width<2) return;
    const int64_t origin=p-half_mod(base+1u,p);
    if (!step) {
        const uint32_t x=uint32_t(2*origin+1);
        if (x<width && lookup[x]!=UINT32_MAX)
            for (uint32_t r=0;r<rows;++r) sink(r,lookup[x]);
        return;
    }
    const int64_t h=rows-1, w=(width>>1)-1;
    const int64_t ax=int64_t(axes.vy)*h, ay=-int64_t(axes.vx)*w;
    const int64_t bx=-int64_t(axes.uy)*h, by=int64_t(axes.ux)*w;
    const int64_t a0=int64_t(axes.vx)*origin, b0=-int64_t(axes.ux)*origin;
    const int64_t amin=-floor_div(-a0-(ax<0?ax:0)-(ay<0?ay:0),p);
    const int64_t amax= floor_div( a0+(ax>0?ax:0)+(ay>0?ay:0),p);
    const int64_t bmin=-floor_div(-b0-(bx<0?bx:0)-(by<0?by:0),p);
    const int64_t bmax= floor_div( b0+(bx>0?bx:0)+(by>0?by:0),p);
    if (amin>amax || bmin>bmax) return;
    int64_t r0=amin*axes.ux+bmin*axes.vx;
    int64_t y0=origin+amin*axes.uy+bmin*axes.vy;
    for (int64_t a=amin;a<=amax;++a,r0+=axes.ux,y0+=axes.uy) {
        int64_t r=r0,y=y0;
        for (int64_t b=bmin;b<=bmax;++b,r+=axes.vx,y+=axes.vy) {
            if (uint64_t(r)>uint64_t(h) || uint64_t(y)>uint64_t(w)) continue;
            const uint32_t rank=lookup[2u*uint32_t(y)+1u];
            if (rank!=UINT32_MAX) sink(uint32_t(r),rank);
        }
    }
}

// T25. A return map on [0,K), where x=2*y+1 and K=floor(width/2).
// The positive-r lattice vectors (a,c), (b,-d) have ad+bc=q.
// Reduce in the short direction only. For 1<K<q, nonzero step modulo
// prime q ensures a,b,c,d>0 and c,d<K<=c+d, so a+b<=q.
// Basis fields are used as {a,c,b,d} here. The old walk keeps its axes.
HB_INLINE Basis return_basis(uint32_t q,uint32_t step,uint32_t K) {
    if(!step||K<=1u||K>=q)return {0,0,0,0};
    uint32_t a=1,b=0,c=q-half_mod(step,q),d=q;
    while(c>=K||d>=K){
        if(c>d){
            const uint32_t f=d>=K ? c/d : (c-K)/d+1u;
            c-=f*d;a+=f*b;
        }else{
            const uint32_t f=c>=K ? d/c : (d-K)/c+1u;
            d-=f*c;b+=f*a;
        }
    }
    return {int32_t(a),int32_t(c),int32_t(b),int32_t(d)};
}
// For an odd q, inv=floor(2^64/q). For any unsigned 64-bit n the
// reciprocal undershoots floor(n/q) by at most one. n-estimate*q<2q,
// so checking the low 32 bits is sufficient even for UINT64_MAX.
HB_INLINE uint32_t mod_q(uint64_t n,uint32_t q,uint64_t inv) {
#if defined(__CUDACC__) || defined(HB_EMULATE_GPU)
    const uint32_t r=uint32_t(n)-uint32_t(__umul64hi(n,inv))*q;
    return r<q?r:r-q;
#else
    (void)inv;return uint32_t(n%q);
#endif
}
HB_INLINE uint32_t div_q(uint64_t n,uint32_t q,uint64_t inv) {
#if defined(__CUDACC__) || defined(HB_EMULATE_GPU)
    const uint32_t v=uint32_t(__umul64hi(n,inv));
    return v+uint32_t(uint32_t(n)-v*q>=q);
#else
    (void)inv;return uint32_t(n/q);
#endif
}
struct Entry { uint32_t row, y; };
HB_INLINE Entry first_return(uint32_t q,uint32_t t,uint64_t inv,uint32_t K,
                              uint32_t a,uint32_t c,uint32_t b,uint32_t d) {
    // Relative to (0,t), round each projection of (0,0) up in lattice
    // coordinates. The result satisfies r in [0,a+b), y in (-d,c).
    // Only low words are needed because the final values fit uint32.
    const uint32_t m=div_q(uint64_t(b)*t,q,inv);
    const uint32_t n=div_q(uint64_t(a)*t+q-1u,q,inv);
    uint32_t r=b*n-a*m,z=t+d-c*m-d*n; // z=y+d in (0,c+d)
    uint32_t y;
    // Canonical first point in strip [0,c+d): either y<c and r<b,
    // or y>=c and r<a. Skip a whole long run at once if axes are skew.
    if(r>=b){
        r-=b;y=z;
        if(r>=b&&y<c){
            const uint32_t i=r/b,j=(c-1u-y)/d+1u,l=i<j?i:j;
            r-=l*b;y+=l*d;
        }
    }else if(z<d){
        r+=a;z+=c;
        if(r<b&&z<d){
            const uint32_t i=(b-1u-r)/a+1u,j=(d-1u-z)/c+1u,l=i<j?i:j;
            r+=l*a;z+=l*c;
        }
        if(r>=b){r-=b;y=z;}else y=z-d;
    }else y=z-d;
    if(y>=K){r+=b;y-=d;}
    return {r,y};
}
template<class Sink>
HB_INLINE void walk_compact(uint32_t q,uint32_t base,uint32_t step,const Basis& axes,
                    uint32_t rows,uint32_t width,const uint32_t* lookup,Sink& sink,uint64_t inv) {
    const uint32_t K=width>>1u;
    if(!K||!rows)return;
    const uint32_t t=q-half_mod(base+1u,q);
    if(!step||K<=1u||K>=q){
        uint32_t y=t;
        const uint32_t delta=q-half_mod(step,q);
        for(uint32_t r=0;r<rows;++r){
            for(uint32_t j=y;j<K;j+=q){
                const uint32_t k=lookup[2u*j+1u];
                if(k!=UINT32_MAX)sink(r,k);
            }
            y+=delta;if(y>=q)y-=q;
        }
        return;
    }
    const uint32_t a=uint32_t(axes.ux),c=uint32_t(axes.uy);
    const uint32_t b=uint32_t(axes.vx),d=uint32_t(axes.vy);
    Entry e=first_return(q,t,inv,K,a,c,b,d);
    uint32_t r=e.row,y=e.y;
    // In the extended strip the successor is +u for y<d and +v
    // otherwise. If +u misses [0,K), +v immediately brings it back.
    // Successor increments fit uint32, even on the final iteration.
    while(r<rows){
        const uint32_t k=lookup[2u*y+1u];
        if(k!=UINT32_MAX)sink(r,k);
        const bool u=y<d,v=y>=K-c;
        r+=(u?a:0u)+(v?b:0u);
        y+=(u?c:0u)-(v?d:0u);
    }
}


// Shared by the host launch dimensions and the device ticket writer.
#ifdef __CUDACC__
__host__
#endif
HB_INLINE uint32_t bucket_index(uint32_t row) { return row/tile_rows; }
HB_INLINE uint32_t ticket(uint32_t row,uint32_t rank,uint32_t ranks) {
    return (row & 255u)*ranks+rank;
}
HB_INLINE uint32_t ticket_word(uint32_t bucket,uint32_t value,uint32_t ranks,uint32_t words) {
    return (bucket*tile_rows+value/ranks)*words+((value%ranks)>>5);
}
HB_INLINE uint32_t ticket_bit(uint32_t value,uint32_t ranks) {
    return 1u<<((value%ranks)&31u);
}
} // namespace horizon_bucket
#undef HB_INLINE
