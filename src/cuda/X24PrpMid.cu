// Equal radix and arithmetic at both TPI values. Only the group size changes.
#include "X23Prp.cuh"
namespace x16_prp_detail {
int run_mid(Arena* a,unsigned bits,unsigned n,const uint32_t* in,uint8_t* out){
    if(bits==4608u&&a->tpi==8u)return classify_chunks<4608,8>(a,n,in,out,bits);
    if(a->tpi!=16u)return -1;
    #define X24_MID(B) case B: return classify_chunks<B,16>(a,n,in,out,bits)
    switch(radix(bits)){
        X24_MID(5120); X24_MID(6144); X24_MID(7168); X24_MID(8192);
        default:return -1;
    }
    #undef X24_MID
}
} // namespace x16_prp_detail
