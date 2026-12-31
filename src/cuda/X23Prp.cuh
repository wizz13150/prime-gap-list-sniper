#pragma once
// X091 T16. Batched base-two Euler-Jacobi screen, matching the T15 filter.
// This unit never reconstructs an integer from a mining header.
#include <cstddef>
#include <cstdint>
#include <new>
#include <cstring>
#include <cuda_runtime.h>
#include <gmp.h>
#include <cgbn/cgbn.h>
#include "X13W5.cuh"
#include "X26Group.cuh"
#include <chrono>

namespace x16_prp_detail {
using Timer26=std::chrono::steady_clock;
inline double delta26(Timer26::time_point a,Timer26::time_point b){
    return std::chrono::duration<double,std::milli>(b-a).count();
}
cudaError_t scalar29(unsigned,const uint32_t*,uint8_t*,unsigned,cudaStream_t);
cudaError_t scalar26(unsigned,const uint32_t*,uint8_t*,unsigned,cudaStream_t);
constexpr uint32_t threads=128u;
constexpr uint32_t chunk=32768u;
// T23: public pitch is a multiple of 256. The private radix of an
// extended kernel rounds up to a whole warp of limbs (1024 bits).
constexpr unsigned max_bits=16384u;
constexpr unsigned high_grid=1024u;
// T27. The transfer and every saved representative fit at the maximum
// physical grid. Pitches 7424..7936 pad to 8192. 32768 x 8192
// needs 32 MiB, 8192 x 16384 needs 16 MiB. Pitch 8192 is capped at
// 8192 rows even though its radix is also used for the shorter pitches.
constexpr unsigned max_grid_wide=8192u;
constexpr unsigned grid_cap(unsigned pitch){return pitch<8192u?chunk:max_grid_wide;}
#ifdef __CUDACC__
__host__ __device__
#endif
constexpr unsigned radix_cap(unsigned bits){return bits<=8192u?chunk:max_grid_wide;}
constexpr unsigned slice_windows=128u;
constexpr size_t arena_bytes=size_t(chunk)*(max_bits/8u);
constexpr size_t state_bytes=size_t(chunk)*(8192u/8u);
static_assert(state_bytes>=size_t(max_grid_wide)*(max_bits/8u),"T27 state capacity");
constexpr size_t total_bytes=arena_bytes+chunk+state_bytes;
constexpr unsigned radix(unsigned bits){
    return bits<=4608u?bits:((bits+1023u)/1024u)*1024u;
}
struct Parameters {
    static constexpr uint32_t TPB=threads;
    static constexpr uint32_t MAX_ROTATION=4u;
    static constexpr uint32_t SHM_LIMIT=0u;
    static constexpr bool CONSTANT_TIME=false;
};
// Only groups supported by the pinned CGBN. The small native pitches
// are selected explicitly by the T24 host, independently of grid size.
constexpr unsigned base_tpi(unsigned bits){
    return bits<1024u?8u:bits>4608u?32u:((bits%512u==0u)?16u:8u);
}
template<unsigned Bits,unsigned Tpi=base_tpi(Bits)> struct Shape {
    // All pitches are exact multiples of the group width. No padding
    // inside CGBN, so the Montgomery radix is exactly 2^Bits.
    static constexpr unsigned tpi=Tpi;
    static_assert(tpi==4u||tpi==8u||tpi==16u||tpi==32u,"CGBN group");
    static_assert(Bits/(tpi*32u)<=18u,"wider limb count than T27");
    static constexpr unsigned per_block=threads/tpi;
    static constexpr unsigned grid_limit=Bits>6144u?high_grid:Bits>=3584u?2048u:(Bits>=2816u?4096u:8192u);
    static_assert(Bits%(tpi*32u)==0u && threads%tpi==0u,"T16 pitch");
    static_assert(sizeof(cgbn_mem_t<Bits>)==Bits/8u,"T16 word vector");
};

// The T15 reciprocal is relative to the live width, not to the storage
// width. Use the high 35 bits even if the top storage words are zero.
template<class E,class B>
__device__ __forceinline__ uint64_t partial_recip(E& e,const B& mod,unsigned live){
    const uint64_t v=(uint64_t(cgbn_extract_bits_ui32(e,mod,live-32u,32u))<<3u) |
                       cgbn_extract_bits_ui32(e,mod,live-35u,3u);
    uint64_t h=~uint64_t(0)/v;
    uint64_t r=~uint64_t(0)-h*v;
    #pragma unroll
    for(unsigned i=0;i<3u;++i){
        r=r+r+1u;
        h=h+h+uint64_t(r>=v);
        if(r>=v)r-=v;
    }
    return h+1u;
}

// For the partial-width path the value at entry is canonical. The two
// most significant live words suffice for the T15 quotient estimator.
// Subtraction uses the storage width and the actual high carries.
template<class E,class B>
__device__ __forceinline__ void partial_apply(E& e,B& x,const B& mod,
                     unsigned live,uint32_t k,uint64_t m){
    if(!k)return;
    if(live<64u){
        #pragma nounroll
        for(unsigned j=0;j<k;++j){
            cgbn_add(e,x,x,x); // live < 64, so storage cannot overflow
            if(cgbn_compare(e,x,mod)>=0)cgbn_sub(e,x,x,mod);
        }
        return;
    }
    const uint64_t head=(uint64_t(cgbn_extract_bits_ui32(e,x,live-32u,32u))<<32u) |
                           cgbn_extract_bits_ui32(e,x,live-64u,32u);
    const uint64_t a=head>>(32u-k);
    const uint32_t q=uint32_t(__umul64hi(a+1ull,m));
    B y,prod;
    const uint32_t hi=cgbn_mul_ui32(e,y,x,1u<<k);
    const uint32_t ph=cgbn_mul_ui32(e,prod,mod,q);
    const int32_t borrow=cgbn_sub(e,x,y,prod);
    if(int64_t(hi)-int64_t(ph)+borrow<0)cgbn_add(e,x,x,mod);
}

// Each lane reads the same exponent window. The top word is never read
// past the candidate, including the case of a one-bit leading window.
template<unsigned Bits>
__device__ __forceinline__ uint32_t digit(const uint32_t* src,unsigned bit){
    const uint32_t i=bit>>5u, low=bit&31u;
    uint32_t v=src[i]>>low;
    if(low>27u && i+1u<Bits/32u)v|=src[i+1u]<<(32u-low);
    return v&31u;
}

template<unsigned Bits,bool Group,class E>
__device__ __forceinline__ bool test(E& e,cgbn_mem_t<Bits>* input){
    using B=typename E::cgbn_t;
    B mod,x;
    cgbn_load(e,mod,input);
    const uint32_t word0=cgbn_get_ui32(e,mod);
    const uint32_t live=Bits-cgbn_clz(e,mod);
    const bool full=live==Bits;
    const uint32_t inverse=0u-cgbn_binary_inverse_ui32(e,word0);
    uint64_t reciprocal=0;
    cgbn_negate(e,x,mod);
    if(full){
        reciprocal=x13_w5::prepare(e,mod);
    }else{
        // Start at 2^live - n, then shift by Bits-live in chunks of
        // at most 31. This avoids the general wide division converter.
        if(live>=64u)reciprocal=partial_recip(e,mod,live);
        cgbn_bitwise_mask_and(e,x,x,int(live));
        unsigned left=Bits-live;
        #pragma nounroll
        while(left){
            const unsigned k=left<31u?left:31u;
            partial_apply(e,x,mod,live,k,reciprocal);
            left-=k;
        }
    }
    // n odd >= 3, hence n >> 1 == (n-1)/2. Process its leading
    // 1..5 bits, then five squares per remaining exponent window.
    unsigned pos=live-1u;
    pos-=1u+(pos-1u)%5u;
    #pragma nounroll
    for(;;){
        const unsigned k=digit<Bits>(input->_limbs,pos+1u);
        if(full)x13_w5::apply(e,x,mod,k,reciprocal);
        else partial_apply(e,x,mod,live,k,reciprocal);
        if(!pos)break;
        pos-=5u;
        #pragma nounroll
        for(unsigned i=0;i<5u;++i){
            if constexpr(Group)x26::grouped(e,x,mod,inverse);
            else cgbn_mont_sqr(e,x,x,mod,inverse);
            // Montgomery representatives can be >= n. The full-width
            // T15 reduction accepts all x < R. For a padded candidate the
            // bound after a square of x < n is x' < n + n^2/R < 2n.
            if(!full && cgbn_compare(e,x,mod)>=0)cgbn_sub(e,x,x,mod);
        }
    }
    cgbn_mont2bn(e,x,x,mod,inverse);
    const unsigned r=word0&7u;
    if(r==1u||r==7u)return cgbn_equals_ui32(e,x,1u);
    B target;
    cgbn_sub_ui32(e,target,mod,1u);
    return cgbn_equals(e,x,target);
}

template<unsigned Bits,unsigned Tpi,bool Group>
__global__ void classify(cgbn_mem_t<Bits>* input,uint8_t* flags,unsigned count){
    using ShapeT=Shape<Bits,Tpi>;
    using Context=cgbn_context_t<ShapeT::tpi,Parameters>;
    using Env=cgbn_env_t<Context,Bits>;
    const unsigned instance=blockIdx.x*ShapeT::per_block+threadIdx.x/ShapeT::tpi;
    if(instance>=count)return;
    Context ctx(cgbn_no_checks,nullptr,instance);
    Env e(ctx);
    const bool ok=test<Bits,Group>(e,input+instance);
    if(threadIdx.x%ShapeT::tpi==0u)flags[instance]=uint8_t(ok);
}

// One handle per host producer. No global current binding or shared
// mutable allocation. Calls on a handle must be serialized by its owner.
// All T27 physical grid caps fit in this page-locked staging region.
// Use the fixed allocation even when a handle is reused at a different pitch.
constexpr size_t host_input_bytes=state_bytes;
struct Arena {
    uint8_t* host=nullptr;
    cudaStream_t stream=nullptr;
    cudaEvent_t ev[4]{};
    double elapsed[3]{};
    unsigned kernel26=1,spin26=0;
    double host_ms[6]{};
    uint8_t* data=nullptr;
    int device=-1;
    bool failed=false;
    // Zero-initialized handles retain T23 dispatch until explicitly configured.
    unsigned pitch=0,tpi=0,grid=0;
};
inline bool supported(unsigned bits){
    return bits>=512u && bits<=max_bits && bits%256u==0u;
}
inline bool tuning(unsigned bits,unsigned tpi,unsigned grid){
    if(!supported(bits))return false;
    const unsigned limit=grid_cap(bits);
    if(grid&&(grid<256u||grid>limit||(grid&(grid-1u))))return false;
    if(!tpi||tpi==base_tpi(bits))return true;
    if(bits<=2048u)return tpi==4u||tpi==8u;
    if(bits==4608u)return tpi==8u;
    return bits>4608u&&bits<=8192u&&tpi==16u;
}
inline bool valid(unsigned bits,unsigned n,const uint32_t* in,const uint8_t* out){
    if(!supported(bits))return false;
    if(!n)return true;
    if(!in||!out||size_t(n)>SIZE_MAX/(bits/8u))return false;
    for(unsigned i=0;i<n;++i){
        const uint32_t* x=in+size_t(i)*(bits/32u);
        if((x[0]&1u)==0u)return false;
        if(x[0]==1u){
            unsigned w=1;
            while(w<bits/32u&&!x[w])++w;
            if(w==bits/32u)return false;
        }
    }
    return true;
}
// At extended widths each CGBN group owns one modulus. Save the Montgomery
// representative between launches so Windows never needs to schedule a
// full 16383-square exponent as a single kernel. A saved x is the value
// immediately BEFORE the digit at offset base, after all five squares.
// Rows with shorter exponents write their final label once and then exit.
template<unsigned Bits,unsigned Tpi,bool Group>
__global__ void classify_slice(cgbn_mem_t<Bits>* input,uint8_t* flags,unsigned count,
                               cgbn_mem_t<Bits>* state,unsigned base,unsigned span){
    using Sh=Shape<Bits,Tpi>;
    using Context=cgbn_context_t<Sh::tpi,Parameters>;
    using Env=cgbn_env_t<Context,Bits>;
    using B=typename Env::cgbn_t;
    static_assert(Bits>2048u && size_t(radix_cap(Bits))*(Bits/8u)<=state_bytes,"T27 slice bounds");
    const unsigned row=blockIdx.x*Sh::per_block+threadIdx.x/Sh::tpi;
    if(row>=count)return;
    Context ctx(cgbn_no_checks,nullptr,row);
    Env e(ctx);
    B mod,x;
    cgbn_load(e,mod,input+row);
    const unsigned live=Bits-cgbn_clz(e,mod);
    const unsigned windows=(live+3u)/5u;
    if(base>=windows)return;
    const bool full=live==Bits;
    const uint32_t word0=cgbn_get_ui32(e,mod);
    const uint32_t inverse=0u-cgbn_binary_inverse_ui32(e,word0);
    uint64_t reciprocal=0;
    if(full)reciprocal=x13_w5::prepare(e,mod);
    else if(live>=64u)reciprocal=partial_recip(e,mod,live);
    if(base==0u){
        cgbn_negate(e,x,mod);
        if(!full){
            cgbn_bitwise_mask_and(e,x,x,int(live));
            unsigned left=Bits-live;
            #pragma nounroll
            while(left){
                const unsigned k=left<31u?left:31u;
                partial_apply(e,x,mod,live,k,reciprocal);
                left-=k;
            }
        }
    }else{
        cgbn_load(e,x,state+row);
    }
    unsigned pos=5u*(windows-1u-base);
    #pragma nounroll
    for(unsigned i=0;i<span;++i){
        const unsigned k=digit<Bits>(input[row]._limbs,pos+1u);
        if(full)x13_w5::apply(e,x,mod,k,reciprocal);
        else partial_apply(e,x,mod,live,k,reciprocal);
        if(!pos)break;
        pos-=5u;
        #pragma nounroll
        for(unsigned j=0;j<5u;++j){
            if constexpr(Group)x26::grouped(e,x,mod,inverse);
            else cgbn_mont_sqr(e,x,x,mod,inverse);
            if(!full && cgbn_compare(e,x,mod)>=0)cgbn_sub(e,x,x,mod);
        }
    }
    if(base+span<windows){
        cgbn_store(e,state+row,x);
        return;
    }
    cgbn_mont2bn(e,x,x,mod,inverse);
    const unsigned r=word0&7u;
    bool ok;
    if(r==1u||r==7u)ok=cgbn_equals_ui32(e,x,1u);
    else{
        B target;
        cgbn_sub_ui32(e,target,mod,1u);
        ok=cgbn_equals(e,x,target);
    }
    if(threadIdx.x%Sh::tpi==0u)flags[row]=uint8_t(ok);
}

template<unsigned Bits,unsigned Tpi=base_tpi(Bits)>
inline int classify_chunks(Arena* a,unsigned n,const uint32_t* in,uint8_t* out,
                           unsigned pitch=Bits){
    using Sh=Shape<Bits,Tpi>;
    if(radix(pitch)!=Bits||!tuning(pitch,Tpi,a->grid))return -1;
    const unsigned grid=a->grid?a->grid:Sh::grid_limit;
    auto* data=reinterpret_cast<cgbn_mem_t<Bits>*>(a->data);
    auto* flags=a->data+arena_bytes;
    while(n){
        constexpr unsigned legacy=Bits<=2048u?chunk:Bits<=4608u?8192u:4096u;
        const unsigned capacity=grid>legacy?grid:legacy;
        static_assert(size_t(radix_cap(Bits))*(Bits/8u)<=host_input_bytes,"T27 pinned staging");
        const unsigned take=n<capacity?n:capacity;
        auto host0=Timer26::now();
        std::memcpy(a->host,in,size_t(take)*(pitch/8u));
        auto host1=Timer26::now();
        cudaError_t status=cudaEventRecord(a->ev[0],a->stream);
        if(status!=cudaSuccess)return int(status);
        if(pitch==Bits){
            status=cudaMemcpyAsync(data,a->host,size_t(take)*(Bits/8u),cudaMemcpyHostToDevice,a->stream);
        }else{
            // The caller supplies exactly pitch/32 words per row. Clear every
            // high byte, even after reusing a handle across different pitches.
            status=cudaMemsetAsync(data,0,size_t(take)*(Bits/8u),a->stream);
            if(status==cudaSuccess)
                status=cudaMemcpy2DAsync(data,Bits/8u,a->host,pitch/8u,pitch/8u,take,cudaMemcpyHostToDevice,a->stream);
        }
        if(status!=cudaSuccess)return int(status);
        status=cudaEventRecord(a->ev[1],a->stream);
        if(status!=cudaSuccess)return int(status);
        for(unsigned i=0;i<take;i+=grid){
            const unsigned left=take-i;
            const unsigned count=left<grid?left:grid;
            const unsigned blocks=(count+Sh::per_block-1u)/Sh::per_block;
            // T29: route by physical count, including the final partial grid.
            // Small tails retain the exact k1/TPI4 path and output offsets.
            if constexpr((Bits==1024u||Bits==1280u)&&Tpi==4u){
                if(a->kernel26==4u&&count>=8192u){
                    status=scalar29(Bits,reinterpret_cast<const uint32_t*>(data+i),flags+i,count,a->stream);
                    if(status!=cudaSuccess)return int(status);
                    continue;
                }
            }
            if constexpr(Bits<=1280u){
                if(a->kernel26==2u){
                    status=scalar26(Bits,reinterpret_cast<const uint32_t*>(data+i),flags+i,count,a->stream);
                    if(status!=cudaSuccess)return int(status);
                    continue;
                }
            }
            // Keep the unsliced T23 path for its original grid sizes.
            // A whole extended grid may otherwise hit the Windows watchdog.
            if constexpr(Bits>2048u){
                if(Bits>8192u||grid>(Bits<=4608u?8192u:Sh::grid_limit)){
                    // Budget by radix and grid. Example: at 300 tests/s,
                    // 8192 rows of 16384 bits average ~0.53 s over 52 launches.
                    const unsigned span=Bits>4608u&&grid>16384u?slice_windows/4u:
                        (Bits>8192u&&grid>4096u)||(Bits>4608u&&grid>8192u)?slice_windows/2u:slice_windows;
                    auto* state=reinterpret_cast<cgbn_mem_t<Bits>*>(flags+chunk);
                    // The preceding grid is complete before its saved state is reused.
                    for(unsigned base=0;base<(pitch+3u)/5u;base+=span){
                        if(a->kernel26==3u)classify_slice<Bits,Tpi,true><<<blocks,threads,0,a->stream>>>(data+i,flags+i,count,state,base,span);
                        else classify_slice<Bits,Tpi,false><<<blocks,threads,0,a->stream>>>(data+i,flags+i,count,state,base,span);
                        status=cudaGetLastError();
                        if(status!=cudaSuccess)return int(status);
                    }
                    continue;
                }
            }
            if constexpr(Bits<=8192u){
                if constexpr(Bits>=1024u){
                    if(a->kernel26==3u)classify<Bits,Tpi,true><<<blocks,threads,0,a->stream>>>(data+i,flags+i,count);
                    else classify<Bits,Tpi,false><<<blocks,threads,0,a->stream>>>(data+i,flags+i,count);
                }else classify<Bits,Tpi,false><<<blocks,threads,0,a->stream>>>(data+i,flags+i,count);
                status=cudaGetLastError();
                if(status!=cudaSuccess)return int(status);
            }
        }
        status=cudaEventRecord(a->ev[2],a->stream);
        if(status==cudaSuccess)status=cudaMemcpyAsync(a->host+host_input_bytes,flags,take,cudaMemcpyDeviceToHost,a->stream);
        if(status==cudaSuccess)status=cudaEventRecord(a->ev[3],a->stream);
        auto host2=Timer26::now();
        // Wait just for our label download. The producer's stream is independent.
        if(status==cudaSuccess)status=cudaEventSynchronize(a->ev[3]);
        if(status!=cudaSuccess)return int(status);
        auto host3=Timer26::now();
        for(unsigned k=0;k<3;k++){
            float ms=0;
            status=cudaEventElapsedTime(&ms,a->ev[k],a->ev[k+1]);
            if(status!=cudaSuccess)return int(status);
            a->elapsed[k]+=ms;
        }
        std::memcpy(out,a->host+host_input_bytes,take);
        auto host4=Timer26::now();
        a->host_ms[1]+=delta26(host0,host1);
        a->host_ms[2]+=delta26(host1,host2);
        a->host_ms[3]+=delta26(host2,host3);
        a->host_ms[4]+=delta26(host3,host4);
        in+=size_t(take)*(pitch/32u);out+=take;n-=take;
    }
    return 0;
}
int run_lo(Arena*,unsigned,unsigned,const uint32_t*,uint8_t*);
int run_mid(Arena*,unsigned,unsigned,const uint32_t*,uint8_t*);
int run_a(Arena*,unsigned,unsigned,const uint32_t*,uint8_t*);
int run_b(Arena*,unsigned,unsigned,const uint32_t*,uint8_t*);
int run_c(Arena*,unsigned,unsigned,const uint32_t*,uint8_t*);
} // namespace x16_prp_detail
