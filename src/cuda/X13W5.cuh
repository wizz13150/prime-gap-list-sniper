#pragma once
// Full-width moduli, T12 quotient estimator with bits relative to the radix.
namespace x13_w5 {
// T9. x may be ANY representative below R, not just x<n.
// v=floor(n/2^(BITS-35)), m=ceil(2^67/v). One division per candidate.
template<class Env, class Bn>
__device__ __forceinline__ uint64_t prepare(Env& e, const Bn& n) {
    const uint64_t v=(uint64_t(cgbn_extract_bits_ui32(e,n,(Env::BITS-32u),32u))<<3u)
                     | cgbn_extract_bits_ui32(e,n,(Env::BITS-35u),3u);
    if(v<(1ull<<34u))return 0ull;
    uint64_t h=0xffffffffffffffffull/v;
    uint64_t r=0xffffffffffffffffull-h*v;
#pragma unroll
    for(unsigned i=0;i<3u;++i){
        r=r+r+1ull;
        h=h+h+uint64_t(r>=v);
        if(r>=v)r-=v;
    }
    return h+1ull;
}
template<class Env, class Bn>
__device__ __forceinline__ void apply(Env& e, Bn& x, const Bn& n, uint32_t k, uint64_t m) {
    if (!k) return;
    Bn y,prod;
    const uint32_t h = cgbn_mul_ui32(e,y,x,1u<<k);
    if (!h && cgbn_compare(e,y,n) < 0) {
        cgbn_set(e,x,y);
        return;
    }
    const uint64_t a = (uint64_t(h)<<32u) | cgbn_extract_bits_ui32(e,y,(Env::BITS-32u),32u);
    const uint64_t upper=__umul64hi(a+1ull,m);
    // Exact quotient < 2^32. Saturate the possible one-unit overshoot.
    const uint32_t q=upper>0xffffffffull?0xffffffffu:uint32_t(upper);
    const uint32_t ph = cgbn_mul_ui32(e,prod,n,q);
    const int32_t borrow = cgbn_sub(e,x,y,prod);
    if (int64_t(h)-int64_t(ph)+borrow < 0)
        cgbn_add(e,x,x,n);
}
}
