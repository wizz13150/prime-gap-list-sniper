// Separate CUDA translation unit to bound per-compiler working set.
#include "X23Prp.cuh"

namespace x16_prp_detail {
int run_c(Arena* a,unsigned bits,unsigned n,const uint32_t* in,uint8_t* out){
    #define X16_DO(B) case B: return classify_chunks<B>(a,n,in,out,bits)
    switch(radix(bits)){
        X16_DO(13312);
        X16_DO(14336);
        X16_DO(15360);
        X16_DO(16384);
        default:return -1;
    }
    #undef X16_DO
}
} // namespace x16_prp_detail
