// T24. Native 512/768, plus 4- and 8-thread alternatives at small widths.
#include "X23Prp.cuh"
namespace x16_prp_detail {
int run_lo(Arena* a,unsigned bits,unsigned n,const uint32_t* in,uint8_t* out){
    const unsigned tpi=a->tpi?a->tpi:base_tpi(bits);
    #define X24_LO(B,T) case (B)+(T): return classify_chunks<B,T>(a,n,in,out,bits)
    switch(bits+tpi){
        X24_LO(512,4); X24_LO(512,8);
        X24_LO(768,4); X24_LO(768,8);
        X24_LO(1024,4); X24_LO(1024,8);
        X24_LO(1280,4);
        X24_LO(1536,4); X24_LO(1536,8);
        X24_LO(1792,4);
        X24_LO(2048,4); X24_LO(2048,8);
        default:return -1;
    }
    #undef X24_LO
}
} // namespace x16_prp_detail
