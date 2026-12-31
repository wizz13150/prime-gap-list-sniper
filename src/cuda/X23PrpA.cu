// Separate CUDA translation unit to bound per-compiler working set.
#include "X23Prp.cuh"

namespace x16_prp_detail {
int run_a(Arena* a,unsigned bits,unsigned n,const uint32_t* in,uint8_t* out){
    #define X16_DO(B) case B: return classify_chunks<B>(a,n,in,out,bits)
    switch(radix(bits)){
        X16_DO(5120);
        X16_DO(6144);
        X16_DO(7168);
        X16_DO(8192);
        default:return -1;
    }
    #undef X16_DO
}
} // namespace x16_prp_detail
