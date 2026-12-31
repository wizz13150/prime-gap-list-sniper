// T25. One PRP stream per handle. The synchronous C interface returns complete labels.
#include "X23Prp.cuh"
#ifdef _WIN32
#define X16_PRP_API extern "C" __declspec(dllexport)
#else
#define X16_PRP_API extern "C" __attribute__((visibility("default")))
#endif

namespace x16_prp_detail {
static int release_prp(Arena* a){
    int err=0;
    auto remember=[&](cudaError_t code){if(!err&&code!=cudaSuccess)err=int(code);};
    if(a->stream)remember(cudaStreamSynchronize(a->stream));
    for(auto e:a->ev)if(e)remember(cudaEventDestroy(e));
    if(a->host)remember(cudaFreeHost(a->host));
    if(a->data)remember(cudaFree(a->data));
    if(a->stream)remember(cudaStreamDestroy(a->stream));
    delete a;
    return err;
}
}
X16_PRP_API int x16_prp_create(void** handle){
    if(!handle)return -1;
    *handle=nullptr;
    using namespace x16_prp_detail;
    Arena* a=new(std::nothrow) Arena;
    if(!a)return -2;
    cudaError_t status=cudaGetDevice(&a->device);
    if(status==cudaSuccess)status=cudaMalloc(reinterpret_cast<void**>(&a->data),total_bytes);
    if(status==cudaSuccess)status=cudaMallocHost(reinterpret_cast<void**>(&a->host),host_input_bytes+chunk);
    if(status==cudaSuccess)status=cudaStreamCreateWithFlags(&a->stream,cudaStreamNonBlocking);
    for(unsigned k=0;k<4&&status==cudaSuccess;k++)
        status=cudaEventCreateWithFlags(&a->ev[k],k==3?cudaEventBlockingSync:cudaEventDefault);
    if(status!=cudaSuccess){release_prp(a);return int(status);}
    *handle=a;
    return 0;
}
X16_PRP_API int x24_prp_configure(void* handle,unsigned bits,unsigned tpi,unsigned grid){
    using namespace x16_prp_detail;
    auto* a=static_cast<Arena*>(handle);
    if(!a||!tuning(bits,tpi,grid))return -1;
    if(a->failed)return -4;
    a->pitch=bits;a->tpi=tpi?tpi:base_tpi(bits);a->grid=grid;
    return 0;
}
// Select the arithmetic and the host wait policy before the probe batch.
X16_PRP_API int x26_prp_configure(void* handle,unsigned which,unsigned spin){
    using namespace x16_prp_detail;
    auto* a=static_cast<Arena*>(handle);
    if(!a||!a->pitch||which<1||which>4||spin>1||
       (which==4&&((a->pitch!=1024&&a->pitch!=1280)||a->tpi!=4||a->grid<8192))||
       (which==2&&a->pitch>1280)||(which==3&&a->pitch<1024))return -1;
    if(a->failed)return -4;
    if(spin!=a->spin26){
        cudaEvent_t ev=nullptr;
        cudaError_t status=cudaEventCreateWithFlags(&ev,spin?cudaEventDefault:cudaEventBlockingSync);
        if(status!=cudaSuccess)return int(status);
        status=cudaEventDestroy(a->ev[3]);
        if(status!=cudaSuccess){(void)cudaEventDestroy(ev);a->failed=true;return int(status);}
        a->ev[3]=ev;a->spin26=spin;
    }
    a->kernel26=which;return 0;
}
X16_PRP_API int x26_prp_times(void* handle,double* elapsed){
    auto* a=static_cast<x16_prp_detail::Arena*>(handle);
    if(!a||!elapsed)return -1;
    if(a->failed)return -4;
    for(unsigned k=0;k<6;k++)elapsed[k]=a->host_ms[k];
    return 0;
}
X16_PRP_API int x16_prp_run(void* handle,unsigned bits,unsigned n,const uint32_t* words_host,uint8_t* flags_host){
    using namespace x16_prp_detail;
    auto* a=static_cast<Arena*>(handle);
    const auto host_start=Timer26::now();
    if(!a||(a->pitch&&a->pitch!=bits)||!valid(bits,n,words_host,flags_host))return -1;
    if(a->failed)return -4;
    if((a->kernel26==4&&((bits!=1024&&bits!=1280)||a->tpi!=4||a->grid<8192))||
       (a->kernel26==2&&bits>1280)||(a->kernel26==3&&bits<1024))return -1;
    for(double& ms:a->host_ms)ms=0;
    for(double& ms:a->elapsed)ms=0;
    if(!n)return 0;
    int device=-1;
    cudaError_t status=cudaGetDevice(&device);
    if(status!=cudaSuccess)return int(status);
    if(device!=a->device)return -3;
    a->host_ms[0]=delta26(host_start,Timer26::now());
    int result=-1;
    #define X16_DO(B) case B:result=classify_chunks<B>(a,n,words_host,flags_host);break
    if(bits<1024u||(a->tpi&&a->tpi!=base_tpi(bits))){
        if(bits<=2048u)result=run_lo(a,bits,n,words_host,flags_host);
        else result=run_mid(a,bits,n,words_host,flags_host);
    }else switch(bits){
        X16_DO(1024); X16_DO(1280); X16_DO(1536); X16_DO(1792);
        X16_DO(2048); X16_DO(2304); X16_DO(2560); X16_DO(2816);
        X16_DO(3072); X16_DO(3328); X16_DO(3584); X16_DO(3840);
        X16_DO(4096); X16_DO(4352); X16_DO(4608);
        default:
            if(bits<=4608u)return -1;
            if(bits<=8192u)result=run_a(a,bits,n,words_host,flags_host);
            else if(bits<=12288u)result=run_b(a,bits,n,words_host,flags_host);
            else result=run_c(a,bits,n,words_host,flags_host);
            break;
    }
    #undef X16_DO
    if(result){
        a->failed=true;
        (void)cudaStreamSynchronize(a->stream);
    }
    a->host_ms[5]=delta26(host_start,Timer26::now());
    return result;
}
// Milliseconds for the last completed submission. A single owner must
// read these counters before submitting another batch on the same handle.
X16_PRP_API int x25_prp_times(void* handle,double* elapsed){
    const auto* a=static_cast<const x16_prp_detail::Arena*>(handle);
    if(!a||!elapsed)return -1;
    if(a->failed)return -4;
    for(unsigned k=0;k<3;k++)elapsed[k]=a->elapsed[k];
    return 0;
}
X16_PRP_API int x16_prp_destroy(void* handle){
    using namespace x16_prp_detail;
    auto* a=static_cast<Arena*>(handle);
    if(!a)return 0;
    int device=-1;
    cudaError_t status=cudaGetDevice(&device);
    if(status!=cudaSuccess)return int(status);
    if(device!=a->device)return -3;
    return release_prp(a);
}
X16_PRP_API int x16_prp(unsigned bits,unsigned n,const uint32_t* words_host,uint8_t* flags_host){
    if(!x16_prp_detail::valid(bits,n,words_host,flags_host))return -1;
    if(!n)return 0;
    void* a=nullptr;
    int rc=x16_prp_create(&a);
    if(rc)return rc;
    rc=x16_prp_run(a,bits,n,words_host,flags_host);
    const int cleanup=x16_prp_destroy(a);
    return rc?rc:cleanup;
}
#undef X16_PRP_API
