// X091 record path. The progression B+rP has an even B and an even P.
// Reuse the exact T15 lattice and row buckets, with one plan per CRT base.
#ifndef X16_SERIAL
#include <cuda_runtime.h>
#endif
#include <cstdint>
#include <cstddef>
#include <initializer_list>
#include "DeepBucketWalk.h"
namespace x16s {
using U=uint32_t;
using L=uint64_t;
using horizon_bucket::Basis;
constexpr U chunk=1048576u;
constexpr U max_rows=1048576u; // caller can split a longer progression
// step and base have up to 512 words. The reciprocal is exact enough for
// all 64-bit dividends. Odd p never divides 2^64. Quotient error <= 1.
__device__ __forceinline__ U rem(const U* a,U n,U p,L inv){
    L v=0;
    while(n){
        v=(v<<32)|a[--n];
        v-=__umul64hi(v,inv)*p;
        if(v>=p)v-=p;
    }
    return U(v);
}
__global__ void prepare(U begin,U end,const U* p,U* b,U* s,Basis* basis,
                        const U* B,const U* P,U nw,U cut){
    const U i=begin+blockIdx.x*blockDim.x+threadIdx.x;
    if(i>=end)return;
    const U q=p[i];
    const L inv=~L(0)/q;
    b[i]=rem(B,nw,q,inv);
    const U step=rem(P,nw,q,inv);
    s[i]=step;
    if(i>=cut)basis[i]=horizon_bucket::make_basis(q,step);
}
__device__ __forceinline__ U residue(U base,U inc,U q,L offset){
    return U((base+L(inc)*(offset%q))%q);
}
struct Mark {
    U* bits;
    U stride;
    __device__ __forceinline__ void operator()(U r,U k)const{
        atomicOr(bits+size_t(r)*stride+(k>>5),1u<<(k&31u));
    }
};
// Dense moduli. Each warp covers neighbouring rows. Visit only odd x.
__global__ void direct(U first_index,U count,const U* p,const U* b,const U* s,
                       L start,U rows,U width,const U* lookup,Mark sink){
    const L j=L(blockIdx.x)*blockDim.x+threadIdx.x;
    if(j>=L(rows)*count)return;
    const U local=U(j/rows),r=U(j-L(local)*rows),i=first_index+local;
    const U q=p[i];
    const U v=residue(b[i],s[i],q,start+r);
    U x=q-v;
    if(!(x&1u))x+=q;
    for(L t=x;t<width;t+=2u*q){
        const U k=lookup[t];
        if(k!=UINT32_MAX)sink(r,k);
    }
}
// Sparse moduli. Once per entire row range, regardless of how many waves
// will be needed. One bucket per row, no bounded ticket list or spill.
__global__ void scatter(U begin,U end,const U* p,const U* b,const U* s,
                        const Basis* axes,L start,U rows,U width,const U* lut,Mark sink){
    const U i=begin+blockIdx.x*blockDim.x+threadIdx.x;
    if(i>=end)return;
    const U q=p[i],step=s[i];
    const U v=residue(b[i],step,q,start);
    horizon_bucket::walk(q,v,step,axes[i],rows,width,lut,sink);
}
// T25. Store the return map in the original axes allocation. Rebuilding
// it invalidates the rectangle projection, so the mode is set once.
__global__ void prepare_compact(U begin,U end,const U* p,const U* s,Basis* axes,U width){
    const U i=begin+blockIdx.x*blockDim.x+threadIdx.x;
    if(i<end)axes[i]=horizon_bucket::return_basis(p[i],s[i],width>>1u);
}
// Long early progressions are divided into disjoint row strips. All
// members of one strip group share a modulus. No additional device state.
__global__ void scatter_compact(U begin,U end,const U* p,const U* b,const U* s,
                       const Basis* axes,L start,U rows,U width,const U* lut,Mark sink,
                       U shift,U span){
    const U id=blockIdx.x*blockDim.x+threadIdx.x;
    const U i=begin+(id>>shift);
    if(i>=end)return;
    const U row=(id&((1u<<shift)-1u))*span;
    if(row>=rows)return;
    const U n=rows-row<span?rows-row:span;
    const U q=p[i],step=s[i];
    const L inv=~L(0)/q;
    const L at=start+row;
    const U a=at<=UINT32_MAX?U(at):horizon_bucket::mod_q(at,q,inv);
    const U v=horizon_bucket::mod_q(b[i]+L(a)*step,q,inv);
    sink.bits+=size_t(row)*sink.stride;
    horizon_bucket::walk_compact(q,v,step,axes[i],n,width,lut,sink,inv);
}

// T24 alternative dense screens. Same bit numbers as X16Sieve::direct.
// The host verifies every dx and supplies the actual parity with the list.
// p is an odd prime <= 100000. p does not divide the primorial step.
__global__ void dense_inverse(U cut,const U* p,const U* s,U* inv,L* rec){
    const U i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i>=cut)return;
    const U q=p[i];
    L v=s[i],a=1;
    for(U e=q-2;e;e>>=1){
        if(e&1u)a=a*v%q;
        v=v*v%q;
    }
    inv[i]=s[i]?U(a):0;
    if(rec)rec[i]=~L(0)/q;
}
// Visit the one row class for each live CRT offset instead of searching
// the whole original interval in every row. Each step is exactly +p.
__global__ void dense_by_rank(U first,U count,const U* p,const U* b,const U* inv,
                      L start,U rows,const U* dx,U ranks,U parity,Mark sink){
    const L j=L(blockIdx.x)*blockDim.x+threadIdx.x;
    if(j>=L(count)*ranks)return;
    const U local=U(j/ranks),k=U(j%ranks),i=first+local;
    const U q=p[i];
    const U x=(b[i]+dx[k]+parity)%q;
    if(!inv[i]){
        if(!x)for(U r=0;r<rows;r++)sink(r,k);
        return;
    }
    const U a=U((L(q-x)*inv[i])%q),t=U(start%q);
    for(U r=(a>=t?a-t:a+q-t);r<rows;r+=q)sink(r,k);
}
// Amortize the two full-width divisions of direct over 16 neighbouring
// warp strips. No reciprocal approximation or input-dependent pruning.
__global__ void dense_strips(U first,U count,const U* p,const U* b,const U* s,
                      L start,U rows,U width,const U* lut,Mark sink){
    const U band=(rows+511u)/512u;
    const L j=L(blockIdx.x)*blockDim.x+threadIdx.x;
    if(j>=L(count)*band*32u)return;
    const U local=U((j>>5)/band),i=first+local;
    const U r0=U((j>>5)%band)*512u+(U(j)&31u);
    if(r0>=rows)return;
    const U q=p[i],step=s[i],inc=(32u*step)%q;
    U v=residue(b[i],step,q,start+r0);
    for(U r=r0;r<rows&&r<r0+512u;r+=32u){
        U x=q-v;
        if(!(x&1u))x+=q;
        for(U t=x;t<width;t+=2u*q){
            const U k=lut[t];if(k!=UINT32_MAX)sink(r,k);
        }
        v+=inc;if(v>=q)v-=q;
    }
}

#ifndef X16_SERIAL

// Dense 3. Own one CRT rank over a strip of rows. All random stores
// target a private 8 KiB shared bitset. Only linear stores leave the CTA.
// P may be divisible by q in a test plan, even if not in real profiles.
constexpr U stripe26=65536u;
__device__ __forceinline__ void strike26(U* scratch,U first,U count,U x,L at,U n,
       const U* p,const U* b,const U* inverse,const L* rec){
    for(U i=first;i<count;i+=256u){
        const U q=p[i],a=inverse[i];
        if(!a){
            if((b[i]+x)%q==0)
                for(U j=0;j<((n+31u)>>5);++j)atomicOr(scratch+j,UINT32_MAX);
            continue;
        }
        // r = -(B+x)/P - at (mod q). q*2^32 exceeds t, and the sum
        // is below 2^50 for q <= 100000 and x <= 2^20.
        const U t=at<=UINT32_MAX?U(at):horizon_bucket::mod_q(at,q,rec[i]);
        const L z=L(q-a)*(b[i]+x)+(L(q)<<32)-t;
        const U base=horizon_bucket::mod_q(z,q,rec[i]);
        for(U r=base;r<n;r+=q)atomicOr(scratch+(r>>5),1u<<(r&31u));
    }
}
__global__ void column26(U first,U count,const U* p,const U* b,const U* inv,
          const L* rec,L start,U rows,const U* dx,U ranks,U parity,U* columns){
    const U index=first+blockIdx.x;
    const U stripe=index/ranks,k=index-stripe*ranks,row=stripe*stripe26;
    const U n=rows-row<stripe26?rows-row:stripe26;
    const U span=(n+31u)>>5,words=(rows+31u)>>5;
    __shared__ U scratch[stripe26/32u];
    for(U j=threadIdx.x;j<span;j+=256u)scratch[j]=0;
    __syncthreads();
    strike26(scratch,threadIdx.x,count,dx[k]+parity,start+row,n,p,b,inv,rec);
    __syncthreads();
    for(U j=threadIdx.x;j<span;j+=256u)columns[size_t(k)*words+(row>>5)+j]=scratch[j];
}

// Exchange bit j of rank k with bit k of rank j by exchanging one
// coordinate bit per step. Missing ranks and rows are filled with zeros.
__device__ __forceinline__ U exchange26(U word,U paired,U lane,U delta,U mask){
    return (lane&delta) ? (word&~mask)|((paired&~mask)>>delta)
                        : (word&mask)|((paired&mask)<<delta);
}
__global__ void transpose26(const U* columns,U rows,U ranks,Mark sink){
    // 256 threads gather 32 ranks x 32 contiguous 32-row words.
    // Pitch 33 is conflict-free for both reads and writes.
    __shared__ U tile[32][33];
    const U lane=threadIdx.x&31u,warp=threadIdx.x>>5u;
    const U tile_index=blockIdx.x/sink.stride,group=blockIdx.x-tile_index*sink.stride;
    const U words=(rows+31u)>>5,base=tile_index*32u;
    for(U i=warp;i<32u;i+=8u){
        const U k=group*32u+i;
        tile[i][lane]=k<ranks&&base+lane<words?columns[size_t(k)*words+base+lane]:0;
    }
    __syncthreads();
    // Every lane of each warp takes the same loop and every shuffle.
    for(U i=warp;i<32u&&base+i<words;i+=8u){
        U word=tile[lane][i];
        word=exchange26(word,__shfl_xor_sync(0xffffffffu,word,1),lane,1,0x55555555u);
        word=exchange26(word,__shfl_xor_sync(0xffffffffu,word,2),lane,2,0x33333333u);
        word=exchange26(word,__shfl_xor_sync(0xffffffffu,word,4),lane,4,0x0f0f0f0fu);
        word=exchange26(word,__shfl_xor_sync(0xffffffffu,word,8),lane,8,0x00ff00ffu);
        word=exchange26(word,__shfl_xor_sync(0xffffffffu,word,16),lane,16,0x0000ffffu);
        const U row=(base+i)*32u+lane;
        if(row<rows)sink.bits[size_t(row)*sink.stride+group]=word;
    }
}
struct Plan {
    U *p=nullptr,*b=nullptr,*s=nullptr,*lut=nullptr,*bits=nullptr,*B=nullptr,*P=nullptr;
    Basis *axes=nullptr;
    U *inverse=nullptr,*dx=nullptr,*columns=nullptr;
    L* rec=nullptr;
    U ranks=0,parity=0,dense=0;
    U count=0,cut=0,rows=0,width=0,stride=0;
    bool valid=false,compact=false;
    U edge[32]{};
    cudaEvent_t ev[4]{};
    cudaStream_t stream=nullptr;
    int device=-1;
    U* hosts[2]{};
    bool configured=false;
    int release(){
        int bad=0;
        if(stream&&cudaStreamSynchronize(stream)!=cudaSuccess)bad=1;
        for(auto ptr:hosts)if(ptr&&cudaFreeHost(ptr)!=cudaSuccess)bad=1;
        if(stream&&cudaStreamDestroy(stream)!=cudaSuccess)bad=1;
        for(auto& e:ev)if(e&&cudaEventDestroy(e)!=cudaSuccess)bad=1;
        if(rec&&cudaFree(rec)!=cudaSuccess)bad=1;
        for(U* item:{p,b,s,lut,bits,B,P,inverse,dx,columns})if(item&&cudaFree(item)!=cudaSuccess)bad=1;
        if(axes&&cudaFree(axes)!=cudaSuccess)bad=1;
        return bad;
    }
};
template<class T> bool reserve(T*& mem,size_t n){
    return n && n<=SIZE_MAX/sizeof(T) && cudaMalloc(reinterpret_cast<void**>(&mem),sizeof(T)*n)==cudaSuccess;
}
static bool init(Plan& x,const U* primes,U count,U cut,const U* origin,const U* step,U nw,
                 const U* lut,U width,U stride,U rows,bool compact=false){
    if(!primes||!count||cut>count||!origin||!step||!nw||nw>512||!lut||
       width<2||width>INT32_MAX||!stride||stride>width/32u+1u||!rows||rows>max_rows||
       (origin[0]&1u)||(step[0]&1u)||primes[0]<3||primes[count-1]>1000000000u)return false;
    x.rows=rows;x.width=width;x.stride=stride;x.count=count;x.cut=cut;
    for(U k=0;k<32u&&(L(1)<<k)<=count-cut;++k)x.edge[k]=primes[cut+(1u<<k)-1u];
    if(!reserve(x.p,count)||!reserve(x.b,count)||!reserve(x.s,count)||!reserve(x.axes,count)||
       !reserve(x.B,nw)||!reserve(x.P,nw)||!reserve(x.lut,width)||!reserve(x.bits,size_t(rows)*stride))return false;
    if(cudaGetDevice(&x.device)!=cudaSuccess||
       cudaStreamCreateWithFlags(&x.stream,cudaStreamNonBlocking)!=cudaSuccess)return false;
    for(U i=0;i<4;i++)if(cudaEventCreateWithFlags(&x.ev[i],i==3?cudaEventBlockingSync:cudaEventDefault)!=cudaSuccess)return false;
    if(cudaMemcpy(x.p,primes,size_t(count)*4,cudaMemcpyHostToDevice)!=cudaSuccess||
       cudaMemcpy(x.B,origin,nw*4u,cudaMemcpyHostToDevice)!=cudaSuccess||
       cudaMemcpy(x.P,step,nw*4u,cudaMemcpyHostToDevice)!=cudaSuccess||
       cudaMemcpy(x.lut,lut,size_t(width)*4,cudaMemcpyHostToDevice)!=cudaSuccess)return false;
    for(U i=0;i<count;){
        U end=i+chunk<count?i+chunk:count;
        prepare<<<(end-i+127u)/128u,128u>>>(i,end,x.p,x.b,x.s,x.axes,x.B,x.P,nw,compact?count:cut);
        if(cudaGetLastError()!=cudaSuccess)return false;
        i=end;
    }
    x.valid=cudaStreamSynchronize(cudaStreamPerThread)==cudaSuccess;
    return x.valid;
}
// Bounds per launch are budgets on uniform expected work. A particular
// progression can be denser. The last row is checked on the host.
static bool enable_compact(Plan& x){
    if(!x.valid||x.compact)return false;
    x.valid=false;
    for(U j=x.cut;j<x.count;){
        U end=j+chunk<x.count?j+chunk:x.count;
        prepare_compact<<<(end-j+127u)/128u,128u>>>(j,end,x.p,x.s,x.axes,x.width);
        if(cudaGetLastError()!=cudaSuccess)return false;
        j=end;
    }
    if(cudaStreamSynchronize(cudaStreamPerThread)!=cudaSuccess)return false;
    x.compact=true;x.valid=true;return true;
}
static U visits(const Plan& x,U j,U n){
    U offset=j-x.cut+1u,band=0;
    while(offset>>=1u)++band;
    return U((L(n)*(x.width>>1u)+x.edge[band]-1u)/x.edge[band]);
}
static U scatter_end(const Plan& x,U j,U n){
    U size=chunk;
    if(x.compact){
        const U cost=visits(x,j,n);
        U cap=(1u<<26)/(cost?cost:1u);
        if(cap<128u)cap=128u;
        if(size>cap)size=cap;
    }
    return size<x.count-j?j+size:x.count;
}
static U strip_shift(const Plan& x,U j,U n){
    const U count=visits(x,j,n);
    U shift=0;
    while(shift<12u&&(512u<<shift)<count&&(1u<<shift)<n)++shift;
    return shift;
}

static int execute(Plan& x,L start,U n,U* bitmap,float* elapsed){
    if(!x.valid||!n||n>x.rows||!bitmap||!elapsed||start>UINT64_MAX-(n-1u))return 1;
    int current=-1;
    if(cudaGetDevice(&current)!=cudaSuccess||
       (current!=x.device&&cudaSetDevice(x.device)!=cudaSuccess))return 8;
    x.valid=false;
    const size_t bytes=size_t(n)*x.stride*4u;
    Mark sink{x.bits,x.stride};
    if(cudaEventRecord(x.ev[0],x.stream)!=cudaSuccess||
       (x.dense!=3&&cudaMemsetAsync(x.bits,0,bytes,x.stream)!=cudaSuccess))return 2;
    if(x.dense==3){
        const U total=((n+stripe26-1u)/stripe26)*x.ranks;
        for(U begin=0;begin<total;){
            const U groups=total-begin<2048u?total-begin:2048u;
            column26<<<groups,256u,0,x.stream>>>(begin,x.cut,x.p,x.b,x.inverse,x.rec,start,n,x.dx,x.ranks,x.parity,x.columns);
            if(cudaGetLastError()!=cudaSuccess)return 3;
            begin+=groups;
        }
        // Same stream: every column is complete before this sole writer
        // initializes every output word. The sparse pass follows it.
        const U tiles=((n+1023u)/1024u)*x.stride;
        transpose26<<<tiles,256u,0,x.stream>>>(x.columns,n,x.ranks,sink);
        if(cudaGetLastError()!=cudaSuccess)return 3;
    }else{
    const U units=x.dense==1?x.ranks:(x.dense==2?((n+511u)/512u)*32u:n);
    const U batch=(x.dense==1?(1u<<20):(1u<<24))/units;
    for(U j=0;j<x.cut;){
        const U size=batch<x.cut-j?batch:x.cut-j;
        const U blocks=(units*size+255u)/256u;
        if(x.dense==1)
            dense_by_rank<<<blocks,256u,0,x.stream>>>(j,size,x.p,x.b,x.inverse,start,n,x.dx,x.ranks,x.parity,sink);
        else if(x.dense==2)
            dense_strips<<<blocks,256u,0,x.stream>>>(j,size,x.p,x.b,x.s,start,n,x.width,x.lut,sink);
        else
            direct<<<blocks,256u,0,x.stream>>>(j,size,x.p,x.b,x.s,start,n,x.width,x.lut,sink);
        if(cudaGetLastError()!=cudaSuccess)return 3;
        j+=size;
    }
    }
    if(cudaEventRecord(x.ev[1],x.stream)!=cudaSuccess)return 4;
    for(U j=x.cut;j<x.count;){
        const U end=scatter_end(x,j,n);
        if(x.compact){
            const U shift=strip_shift(x,j,n);
            const U span=(n+(1u<<shift)-1u)>>shift;
            const U blocks=(((end-j)<<shift)+127u)/128u;
            scatter_compact<<<blocks,128u,0,x.stream>>>(j,end,x.p,x.b,x.s,x.axes,start,n,x.width,x.lut,sink,shift,span);
        }else
            scatter<<<(end-j+127u)/128u,128u,0,x.stream>>>(j,end,x.p,x.b,x.s,x.axes,start,n,x.width,x.lut,sink);
        if(cudaGetLastError()!=cudaSuccess)return 5;
        j=end;
    }
    if(cudaEventRecord(x.ev[2],x.stream)!=cudaSuccess||
       cudaMemcpyAsync(bitmap,x.bits,bytes,cudaMemcpyDeviceToHost,x.stream)!=cudaSuccess||
       cudaEventRecord(x.ev[3],x.stream)!=cudaSuccess||
       cudaEventSynchronize(x.ev[3])!=cudaSuccess)return 6;
    for(U i=0;i<3;i++)if(cudaEventElapsedTime(elapsed+i,x.ev[i],x.ev[i+1])!=cudaSuccess)return 7;
    x.valid=true;return 0;
}
#endif
}
#ifndef X16_SERIAL
#ifdef _WIN32
#define X16_EXPORT extern "C" __declspec(dllexport)
#else
#define X16_EXPORT extern "C" __attribute__((visibility("default")))
#endif
#include <new>
X16_EXPORT int x16_sieve_create(void** slot,const uint32_t* primes,uint32_t count,uint32_t cut,
 const uint32_t* base,const uint32_t* step,uint32_t nw,const uint32_t* lut,uint32_t width,uint32_t nwrow,uint32_t rows){
    if(!slot)return 1;
    *slot=nullptr;
    auto* a=new(std::nothrow) x16s::Plan;
    if(!a)return 2;
    if(!x16s::init(*a,primes,count,cut,base,step,nw,lut,width,nwrow,rows)){a->release();delete a;return 3;}
    *slot=a;return 0;
}
X16_EXPORT int x25_sieve_create(void** slot,const uint32_t* primes,uint32_t count,uint32_t cut,
 const uint32_t* base,const uint32_t* step,uint32_t nw,const uint32_t* lut,uint32_t width,uint32_t nwrow,uint32_t rows,uint32_t compact){
    if(!slot||compact>1)return 1;
    *slot=nullptr;
    auto* a=new(std::nothrow) x16s::Plan;
    if(!a)return 2;
    if(!x16s::init(*a,primes,count,cut,base,step,nw,lut,width,nwrow,rows,compact!=0)||
       (compact&&!x16s::enable_compact(*a))){a->release();delete a;return 3;}
    *slot=a;return 0;
}
X16_EXPORT int x24_sieve_configure(void* slot,uint32_t mode,const uint32_t* dx,uint32_t ranks,uint32_t parity){
    using namespace x16s;
    auto* a=static_cast<Plan*>(slot);
    if(!a||!a->valid||a->dense||mode>3||a->width>1048577u)return 1;
    if(!mode||!a->cut)return 0;
    if(mode==1||mode==3){
        if(!dx||parity>1||!ranks||ranks>524288u||(ranks+31u)/32u!=a->stride)return 2;
        for(U j=0;j<ranks;j++)
            if(dx[j]>=a->width-parity||!((dx[j]+parity)&1u)||(j&&dx[j]<=dx[j-1]))return 3;
        if(!reserve(a->inverse,a->cut)||!reserve(a->dx,ranks))return 4;
        if(mode==3&&(!reserve(a->rec,a->cut)||
           !reserve(a->columns,size_t((a->rows+31u)>>5)*ranks)))return 4;
        if(cudaMemcpy(a->dx,dx,size_t(ranks)*4u,cudaMemcpyHostToDevice)!=cudaSuccess)return 5;
        a->ranks=ranks;a->parity=parity;
        dense_inverse<<<(a->cut+127u)/128u,128u>>>(a->cut,a->p,a->s,a->inverse,a->rec);
        if(cudaGetLastError()!=cudaSuccess||cudaStreamSynchronize(cudaStreamPerThread)!=cudaSuccess)return 6;
    }
    a->dense=mode;
    return 0;
}
// Plan owns the host planes until both workers have joined. Pinning
// is optional. If scarce, the caller provides two reusable CPU buffers.
X16_EXPORT int x25_sieve_configure(void* slot,uint32_t compact,uint32_t overlap,uint32_t** planes,uint32_t* pinned){
    using namespace x16s;
    auto* a=static_cast<Plan*>(slot);
    if(!a||!a->valid||a->configured||!planes||!pinned||overlap>1u||compact!=U(a->compact))return 1;
    planes[0]=planes[1]=nullptr;*pinned=0;
    a->configured=true;
    const size_t bytes=size_t(a->rows)*a->stride*sizeof(U);
    if(!overlap||bytes>size_t(256u)*1024*1024)return 0;
    for(U i=0;i<2;++i){
        void* ptr=nullptr;
        cudaError_t err=cudaMallocHost(&ptr,bytes);
        if(err==cudaErrorMemoryAllocation){
            (void)cudaGetLastError();
            if(i&&cudaFreeHost(a->hosts[0])!=cudaSuccess)return 2;
            a->hosts[0]=nullptr;return 0;
        }
        if(err!=cudaSuccess)return 3;
        a->hosts[i]=static_cast<U*>(ptr);
    }
    *pinned=2;planes[0]=a->hosts[0];planes[1]=a->hosts[1];
    return 0;
}
X16_EXPORT int x16_sieve_run(void* slot,uint64_t start,uint32_t n,uint32_t* bits,float* elapsed){
    if(!slot)return 1;
    return x16s::execute(*static_cast<x16s::Plan*>(slot),start,n,bits,elapsed);
}
X16_EXPORT int x16_sieve_destroy(void* slot){
    auto* a=static_cast<x16s::Plan*>(slot);
    if(!a)return 0;
    int bad=a->release();delete a;return bad;
}
#endif
