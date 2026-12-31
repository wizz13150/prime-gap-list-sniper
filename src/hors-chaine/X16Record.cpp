// Separate arithmetic entry point to the X091 library. No network or chain.
#define WIN32_LEAN_AND_MEAN
#define NOMINMAX
#include "X16Host.h"
#include <cstdio>
#include <chrono>
#include <future>
#include <list>
#include <windows.h>
#include "X25Supply.h"
#include "X30Checks.h"
#include "X18Depth.h"
namespace x16 {
class Modules {
    HMODULE h=nullptr,prpLib=nullptr;
    template<class T> void get(T& f,const char* name){
        auto p=GetProcAddress(prpLib&&std::strncmp(name,"x16_prp_",8)==0?prpLib:h,name);
        static_assert(sizeof(f)==sizeof(p),"Win64 function pointer");
        require(p!=nullptr,name);std::memcpy(&f,&p,sizeof(p));
    }
public:
    using Init=int(*)(void**);
    using Close=int(*)(void*);
    using Work=int(*)(void*,U,U,const U*,uint8_t*);
    using SInit=int(*)(void**,const U*,U,U,const U*,const U*,U,const U*,U,U,U,U);
    using SRun=int(*)(void*,L,U,U*,float*);
    using Setup25=int(*)(void*,U,U,U**,U*);
    using Times25=int(*)(void*,double*);
    Setup25 setup25=nullptr;
    Times25 times25=nullptr,times26=nullptr;
    using Config26=int(*)(void*,U,U);
    Config26 setup26=nullptr;
    using ConfigPRP=int(*)(void*,U,U,U);
    using ConfigSieve=int(*)(void*,U,const U*,U,U);
    ConfigPRP prp_config=nullptr;
    ConfigSieve sieve_config=nullptr;
    Init init=nullptr;Close close=nullptr,free_plan=nullptr;Work submit=nullptr;
    SInit plan=nullptr;SRun mark=nullptr;
    explicit Modules(bool alt){
        std::wstring name(32768,L'\0');
        const auto n=GetModuleFileNameW(nullptr,name.data(),DWORD(name.size()));
        require(n&&n<name.size(),"cannot resolve executable");
        name.resize(n);
        name.resize(name.find_last_of(L"\\/")+1u);name+=L"gapminer-cuda.dll";
        h=LoadLibraryExW(name.c_str(),nullptr,LOAD_WITH_ALTERED_SEARCH_PATH);
        require(h!=nullptr,"cannot load gapminer-cuda.dll beside this program");
        try{
            if(alt){
                name.resize(name.find_last_of(L"\\/")+1u);name+=L"x18-prp.dll";
                prpLib=LoadLibraryExW(name.c_str(),nullptr,LOAD_WITH_ALTERED_SEARCH_PATH);
                require(prpLib!=nullptr,"cannot load separate PRP library");
            }
            get(setup26,"x26_prp_configure");get(times26,"x26_prp_times");
            get(setup25,"x25_sieve_configure");get(times25,"x25_prp_times");
            get(prp_config,"x24_prp_configure");get(sieve_config,"x24_sieve_configure");
            get(init,"x16_prp_create");get(close,"x16_prp_destroy");get(submit,"x16_prp_run");
            get(plan,"x25_sieve_create");get(free_plan,"x16_sieve_destroy");get(mark,"x16_sieve_run");
        }catch(...){if(prpLib)FreeLibrary(prpLib);FreeLibrary(h);throw;}
    }
    Modules(const Modules&)=delete;
    ~Modules(){if(prpLib)FreeLibrary(prpLib);if(h)FreeLibrary(h);}
};
struct Device {
    Modules dll;
    void *prp=nullptr,*plan=nullptr,*second27=nullptr;
    const Geometry& g;
    std::vector<U> staging;
    double prp_ms=0;
    U* hosts[2]{};
    U pinned=0;bool hybrid29=false;
    double h2d=0,kernel=0,d2h=0;
    double host26[6]{};
    L tests=0,calls=0;
    void sample(void* handle=nullptr){
        if(!handle)handle=prp;
        double tm[3]={};require(!dll.times25(handle,tm),"T25 event timing");
        double v[6]={};require(!dll.times26(handle,v),"PRP host timing");
        for(unsigned j=0;j<6;++j)host26[j]+=v[j];
        h2d+=tm[0];kernel+=tm[1];d2h+=tm[2];
    }
    explicit Device(const Geometry& shape,bool alt):dll(alt),g(shape){}
    int release(){
        int err=0;
        if(second27){err|=dll.close(second27);second27=nullptr;}
        if(prp){err|=dll.close(prp);prp=nullptr;}
        if(plan){err|=dll.free_plan(plan);plan=nullptr;}
        return err;
    }
    ~Device(){release();}
    void bind(const Options& o,const std::vector<U>& primes,bool overlap,bool compact){
        hybrid29=o.kernel26==4;
        const U nw=g.bits/32u;
        std::vector<U> b(nw),s(nw);
        pack(g.base,b.data(),nw);pack(g.step,s.data(),nw);
        const auto first=primes.begin()+g.k;
        const U cut=U(std::upper_bound(first,primes.end(),100000u)-first);
        require(!dll.plan(&plan,primes.data()+g.k,U(primes.size()-g.k),cut,b.data(),s.data(),nw,g.lut.data(),
                          g.extent(),g.stride,o.rows,U(compact)),"sieve allocation, prime preparation or launch");
        require(!dll.sieve_config(plan,o.dense,g.dx.data(),g.ranks,g.parity),"dense screen config");
        require(!dll.setup25(plan,U(compact),U(overlap),hosts,&pinned),"T25 sieve stream");
        require(!dll.init(&prp),"PRP allocation");
        require(!dll.prp_config(prp,g.bits,o.prp_tpi,o.prp_grid),"TPI/grid not supported at this pitch");
        require(!dll.setup26(prp,o.kernel26,o.spin26),"unsupported kernel or wait mode");
        if(o.flights27==2){
            require(!dll.init(&second27)&&!dll.prp_config(second27,g.bits,o.prp_tpi,o.prp_grid)&&
                    !dll.setup26(second27,o.kernel26,o.spin26),"second PRP arena");
        }
    }
    void verify(const std::vector<mpz_class>& x,std::vector<uint8_t>& flags){
        require(!x.empty()&&x.size()<=32768u,"fusion width");
        const auto start=Time::now();
        const U pitch=g.bits/32;
        staging.resize(x.size()*pitch);
        for(size_t j=0;j<x.size();j++){
            require(x[j]>=3&&mpz_odd_p(x[j].get_mpz_t()),"PRP input");
            pack(x[j],staging.data()+j*pitch,pitch);
        }
        flags.assign(x.size(),0xff);
        require(!dll.submit(prp,g.bits,U(x.size()),staging.data(),flags.data()),"GPU PRP failed");
        sample();
        require(*std::max_element(flags.begin(),flags.end())<=1,"GPU flag");
        prp_ms+=ms(start);tests+=x.size();++calls;
    }
    void qualify(){
        const auto nw=g.bits/32;
        std::vector<mpz_class> probe;
        require(g.live_bits>=512&&g.live_bits<=16384&&g.bits==(std::max)(g.native_small?512u:1024u,((g.live_bits+255u)/256u)*256u),"T24 storage");
        // The original T16 positives keep their original native widths.
        static constexpr U delta[]={99567,99965,99747,99059,96653,99113,98009,95373,99407,95307,99969,99387,97725,99767,95613,99783,95073};
        if(g.bits<=4608u){
            const U slot=(g.bits-512u)/256u;
            mpz_class prime=(mpz_class(1)<<g.bits)-delta[slot];
            require(mpz_probab_prime_p(prime.get_mpz_t(),25)>0,"fixture");
            probe.push_back(prime);
        }else{
            // Base-two Euler fixture only, NOT a primality claim. For prime t,
            // t divides 2^(t-1)-1, so 2^((n-1)/2)=1 mod n for n=2^t-1.
            U t=g.bits-1;
            for(;;t-=2){
                U f=3;while(f*f<=t && t%f)f+=2;
                if(f*f>t)break;
            }
            probe.push_back((mpz_class(1)<<t)-1);
        }
        if(g.live_bits<g.bits){
            probe.push_back((mpz_class(1)<<512u)-99567u);
            probe.push_back((mpz_class(1)<<g.live_bits)-1);
        }
        for(U j=0;j<20;j++)probe.push_back(g.base+g.parity+g.dx[j%g.ranks]);
        probe.push_back((mpz_class(1)<<(nw*32))-1);
        probe.push_back(3);probe.push_back(341);probe.push_back(2047);
        std::vector<uint8_t> flags;
        verify(probe,flags);
        require(flags[0]==1&&(g.live_bits==g.bits||flags[1]==1),"cold positive rejected");
        for(size_t i=0;i<probe.size();i++)require(flags[i]==oracle(probe[i]),"GMP PRP mismatch");
        std::cerr<<"[x16-gmp] bits="<<g.live_bits<<" storage="<<g.bits<<" n="<<flags.size()<<" errors=0\n";
        if(hybrid29){
            // The tiny warm-up above deliberately uses CGBN. Cross 8192
            // and force a real scalar grid before accepting any work.
            const auto ref=flags;
            std::vector<mpz_class> batch;batch.reserve(8193);
            for(size_t j=0;j<8193;++j)batch.push_back(probe[j%probe.size()]);
            verify(batch,flags);
            for(size_t j=0;j<flags.size();++j)require(flags[j]==ref[j%ref.size()],"T29 scalar probe failed");
            std::cerr<<"[x29-gmp] hybrid=1 n="<<flags.size()<<" errors=0\n";
        }
        for(auto& v:host26)v=0;
        tests=calls=0;prp_ms=h2d=kernel=d2h=0;
    }
};
class Results {
    std::FILE* out=nullptr;
public:
    explicit Results(const std::string& path){
        out=std::fopen(path.c_str(),"wbx");
        require(out!=nullptr,"new result path required (file exists or parent inaccessible)");
    }
    void line(const std::string& s){
        require(std::fwrite(s.data(),1,s.size(),out)==s.size()&&std::fputc('\n',out)!=EOF&&std::fflush(out)==0,"record write failed");
    }
    ~Results(){if(out)std::fclose(out);}
};
int run(const Options& o){
    using namespace x18;
    const auto init=Time::now();
    Geometry g;g.native_small=o.native_small;g.open(o.file,o.shift,o.prefix,o.head);
    g.bounds(o.start+(o.plans-1)*o.rows,o.rows);
    require(!o.deep10||o.depth==1000000000u,"extension needs 1e9");
    require(!o.alt||(g.bits==2048||g.bits==2304),"PRP module widths");
    auto cfg=settings(o);cfg.burst27=o.burst27;cfg.flights27=o.flights27;cfg.fill27=o.fill27;
    std::atomic<bool> requested28{false};
    require(!o.lead28||(o.priority28&&o.lead28<=retained(o)),"T28 lead count");
    cfg.lead28=o.lead28;cfg.period28=retained(o);
    cfg.priority28=o.priority28;cfg.drain28=o.drain28;
    cfg.requested28=[&]{return requested28.load();};
    const auto locked=minimum_core(g,cfg);
    const double logp=x16rings::detail::logarithm(g.base);
    cfg.mean28=logp/(1.781072417990198*std::log(double(o.depth)));
    Model model(g.width,g.ranks,logp,o.deep10?10000000000ULL:o.depth,o.target,locked);
    if(o.wings)model.wings(g,logp);
    const auto primes=table(g,o.depth);
    auto setting=[](const char* name,bool fallback){
        const char* v=std::getenv(name);
        if(!v||!*v)return fallback;
        require(!std::strcmp(v,"1")||!std::strcmp(v,"0"),name);
        return *v=='1';
    };
    const bool overlap=o.pipeline&&setting("SNIPER_T25_OVERLAP",true);
    const bool compact=o.pipeline&&setting("SNIPER_T25_BUCKET",true);
    require(!o.deep10&&!o.alt,"T25 standalone build, no external CUDA module");
    require((o.kernel26==1)||(o.kernel26==2&&g.bits<=1280)||(o.kernel26==3&&g.bits>=1024)||
            (o.kernel26==4&&g.live_bits>=1024&&g.live_bits<=1280&&o.prp_tpi==4&&o.prp_grid>=8192),"T29 kernel width or fallback");
    const bool tail26=o.pipeline&&setting("SNIPER_T26_TAIL",true);
    require((!o.priority28&&!o.drain28)||overlap,"T28 requires overlapping pipeline");
    require(o.flights27==1||overlap,"dual requires T25 overlap");
    Device d(g,o.alt);d.bind(o,primes,overlap,compact);d.qualify();
    if(o.flights27==2){std::swap(d.prp,d.second27);d.qualify();std::swap(d.prp,d.second27);}
    x18depth::Extra extra;
    if(o.deep10)extra.init(g,o.rows);
    Results file(o.output);
    x18::Checks checks(cfg);
    const auto start=Time::now();
    std::unique_ptr<Post30> post;
    double tail_check30=0;
    if(o.async30){
        post=std::make_unique<Post30>(cfg,o.check_depth30,start);
        cfg.post30=[&](L idx,const x16rings::Row& r,const State& v){post->add(idx,r,v);};
    }
    std::cerr<<std::setprecision(9)<<"[x18-open] shift="<<g.shift<<" bits="<<g.live_bits<<" storage="<<g.bits<<" head="<<o.head
        <<" k="<<g.k<<" width="<<g.width<<" ranks="<<g.ranks<<" depth="<<(o.deep10?10000000000ULL:o.depth)
        <<" overlap="<<overlap<<" compact="<<compact<<" pinned="<<d.pinned<<" workers="<<o.workers
        <<" kernel="<<o.kernel26<<" prp_wait="<<o.spin26<<" tail26="<<tail26
        <<" flights="<<o.flights27<<" burst="<<o.burst27<<" fill="<<o.fill27<<" pipeline="<<o.pipeline<<" dense="<<o.dense<<" prp_tpi="<<(o.kernel26==2?1:o.prp_tpi?o.prp_tpi:(g.bits>4608u?32u:g.bits<1024u?8u:g.bits%512u==0?16u:8u))
        <<" lead="<<o.lead28<<" priority="<<o.priority28<<" drain="<<o.drain28<<" mean28="<<cfg.mean28
        <<" rows="<<o.rows<<" keep="<<retained(o)<<" plans="<<o.plans<<" rescue="<<cfg.rescue_ring
        <<" prefilter="<<o.prefilter<<" growth="<<cfg.growth<<" active="<<o.active<<" batch="<<o.batch<<" fast="<<o.fast<<" alt="<<o.alt<<" init_ms="<<ms(init)<<"\n";
    L started=0,accepted=0,reported=0,consumed=0;
    Timeline25 timeline;
    Prepared25 batch25;
    L selected_hash=0;
    struct Bin26 { L calls=0,tests=0;double elapsed=0; };
    Bin26 sizes[4]{};
    L stop_retired29=0,stop_tests29=0,scalar_tests29=0,scalar_grids29=0;
    bool first_batch[2]={true,true};double first_report=0,first_pair=0,stop_at=0,first_confirm=0;
    double spot_ms=0;
    L spot=0;
    double stage=0,starved=0,prp_sum=0,elapsed27[2]={};
    std::unique_ptr<Supply25> supply;
    double dense_ms=0,bucket_ms=0,read_ms=0,score_sum=0,test_sum=0;
    L live_sum=0,rescued_report=0,empty_report=0,side_report=0,rescued35=0,empty35=0;
    double sieve=0,extra_ms=0,rank_ms=0,rank_wait=0,audit=0,best=0;
    struct Prepared {Selection chosen;L at=0;double rank=0;};
    std::vector<U> reusable; // one writer, acquired future precedes each new transfer
    std::future<Prepared> future;
    auto launch=[&](){
        if(started==o.plans||interrupted)return;
        const L at=o.start+started*o.rows;
        auto t=Time::now();
        std::vector<U> fresh;
        auto& plane=o.pipeline?reusable:fresh;
        plane.resize(size_t(g.stride)*o.rows);float tm[3]={};
        require(!d.dll.mark(d.plan,at,o.rows,plane.data(),tm),"X18 sieve");
        sieve+=ms(t);dense_ms+=tm[0];bucket_ms+=tm[1];read_ms+=tm[2];
        if(o.audit&&!started){
            t=Time::now();
            audit_row(g,primes,at,plane.data());
            if(o.rows>1)audit_row(g,primes,at+o.rows-1,plane.data()+size_t(o.rows-1)*g.stride);
            audit+=ms(t);
            std::cerr<<"[x18-audit] base_depth="<<o.depth<<" first_last=PASS\n";
        }
        if(o.deep10)extra_ms+=extra.apply(at,o.rows,plane,o.audit&&!started);
        future=std::async(std::launch::async,[&,at,storage=std::move(fresh)]{
            const auto& p=o.pipeline?reusable:storage;
            const auto stamp=Time::now();Prepared r;r.at=at;
            r.chosen=choose(g,o,model,at,p);r.rank=ms(stamp);return r;
        });++started;
    };
    Prepared current;
    size_t cursor=0;
    auto acquire=[&](){
        if(!future.valid())return false;
        const auto t=Time::now();
        current=future.get();rank_wait+=ms(t);
        rank_ms+=current.rank;cursor=0;++consumed;
        accepted+=current.chosen.rows.size();
        L fp=14695981039346656037ull;
        for(const auto& row:current.chosen.meta){
            fp=(fp^(current.at+row.row))*1099511628211ull;
            fp=(fp^row.quality.live)*1099511628211ull;
        }
        selected_hash=(selected_hash*1099511628211ull)^fp;
        score_sum+=current.chosen.probability;test_sum+=current.chosen.expected;live_sum+=current.chosen.remaining;
        launch();
        return true;
    };
    auto publish30=[&](L idx,const mpz_class& origin,const Gap& gap,double offered){
            require(gap.rechecked&&!gap.pending&&gap.merit>=o.report,"T30 unverified output");
            Selection one;one.meta.resize(1);one.meta[0].row=0;
            one.rows.push_back({origin,g.width,{}});
            Gap y=gap;y.row=0;
            const bool insideL=gap.left>=origin,insideR=gap.right<origin+g.width;
            if(insideL||insideR){++rescued_report;if(y.merit>=35)++rescued35;}
            else{++empty_report;if(y.merit>=35)++empty35;}
            if(insideL!=insideR)++side_report;
            file.line(record(g,o,one,idx,y));if(!reported){first_report=ms(start);first_confirm=first_report-offered;}++reported;best=(std::max)(best,y.merit);
    };
    auto emit=[&](const Slot& x,const Gap& a){
        if(a.merit<o.report)return;
        const double offered=ms(start);
        if(!first_pair)first_pair=offered;
        checks.add(a,[&,idx=x.index,origin=x.row.origin,offered](const Gap& gap){
            publish30(idx,origin,gap,offered);
        });
    };
    const U grid=o.prp_grid?o.prp_grid:g.bits>6144?1024:g.bits>=3584?2048:g.bits>=2816?4096:8192;
    auto print=[&](const Stats& s,const char* tag){
        const double wall=ms(start),gross=ms(init);
        auto q=supply?supply->snapshot():Snapshot25{};
        auto timing=timeline.snapshot();q.overlap=timing.overlap;
        const double prp_time=o.flights27==2?timing.busy:s.submit_ms;
        std::cerr<<tag<<" plans="<<consumed<<" raw="<<consumed*o.rows<<" admitted="<<accepted
            <<" inserted="<<s.inserted<<" retired="<<s.retired<<" tests="<<s.tested<<" calls="<<s.calls
            <<" grid_cap="<<grid<<" grids_est="<<s.physical<<" grids99_est="<<s.near_full<<" full_est="<<s.full
            <<" dropped="<<s.outcome.dropped<<" provisional="<<s.outcome.provisional_drops+s.outcome.provisional_low
            <<" reported="<<reported<<" best="<<best<<" queued="<<(post?post->posted:checks.queued)<<" checked="<<(post?post->completed:checks.completed)
            <<" async_checks="<<o.async30<<" check_depth="<<o.check_depth30<<" check_stall_ms="<<checks.stall30
            <<" check_tail_ms="<<(post?post->tail_ms:tail_check30)<<" check_peak="<<(post?post->peak:0)
            <<" check_queue_ms="<<(post?post->cost.wait:0)<<" check_enqueue_ms="<<(post?post->enqueue_ms:0)
            <<" check_sieve_ms="<<(post?post->cost.sieve:0)<<" check_gmp_ms="<<(post?post->cost.gmp:0)
            <<" check_before="<<(post?post->cost.initial:0)<<" check_after="<<(post?post->cost.live:0)
            <<" end_work_ms="<<(post?post->cost.ends:0)<<" first_offer_ms="<<(post?post->first_offer:0)
            <<" repairs30="<<(post?post->repairs:0)<<" walked30="<<(post?post->walked:0)
            <<" check_drops="<<(post?post->drops:0)<<" deferred30="<<s.deferred30
            <<" rescued_report="<<rescued_report<<" empty_report="<<empty_report<<" one_out_report="<<side_report
            <<" rescued35="<<rescued35<<" empty35="<<empty35
            <<" admitted_live="<<(accepted?double(live_sum)/accepted:0)<<" expected_prp="<<(accepted?test_sum/accepted:0)
            <<" expected_target="<<(accepted?score_sum/accepted:0)
            <<" dense_ms="<<dense_ms<<" bucket_ms="<<bucket_ms<<" bitmap_ms="<<read_ms
            <<" feed_ms="<<s.feed_ms<<" consume_ms="<<s.consume_ms<<" finish_ms="<<s.finish_ms
            <<" overlap="<<overlap<<" compact="<<compact<<" pinned="<<d.pinned<<" workers="<<o.workers
            <<" marked="<<q.marked<<" ranked="<<q.ranked<<" ready="<<q.queue<<" ready_peak="<<q.peak
            <<" host_overlap_ms="<<q.overlap<<" stage_ms="<<stage<<" queue_wait_ms="<<starved
            <<" first_prp_ms="<<timing.first<<" last_prp_ms="<<timing.last<<" gap_max_ms="<<timing.longest<<" gap_sum_ms="<<timing.idle
            <<" flights="<<o.flights27<<" prp_union_ms="<<timing.busy<<" duplex_ms="<<timing.dual<<" prp_sum_ms="<<prp_sum
            <<" focus="<<o.focus29<<" check_threads="<<(cfg.confirm29?cfg.confirm29:(std::min)(cfg.workers,3u))
            <<" focus_rows="<<s.focus_rows29<<" focus_groups="<<s.focus_groups29<<" focus_tests="<<s.focus_tests29
            <<" focus_full="<<s.focus_full29<<" working_peak="<<s.working_peak29<<" fresh_tests="<<s.fresh29
            <<" carried_tests="<<s.carry29<<" stop_retired="<<stop_retired29<<" stop_tests="<<stop_tests29
            <<" retired_h="<<double(s.retired)*3600000./(std::max)(1.,gross)
            <<" running_h="<<double(stop_at?stop_retired29:s.retired)*3600000./(std::max)(1.,stop_at?stop_at:wall)
            <<" k4_tests="<<scalar_tests29<<" k4_grids="<<scalar_grids29
            <<" lead="<<o.lead28<<" lead_rows="<<s.heads28<<" priority="<<o.priority28<<" drain="<<o.drain28<<" first_pair_ms="<<(post?post->first_pair():first_pair)<<" first_confirm_ms="<<first_confirm
            <<" hard_stop="<<int(interrupted!=0)<<" stop_at_ms="<<stop_at<<" stop_seen="<<int(requested28.load())<<" stop_skipped="<<s.skipped28
            <<" stop_kept="<<s.mature28<<" stop_closed="<<s.closed28<<" stop_prp="<<s.drain_tests28
            <<" stop_calls="<<s.drain_calls28<<" drain_ms="<<s.drain_ms28<<" stop_total_ms="<<(stop_at?wall-stop_at:0.)
            <<" age_trigger="<<s.old_ready28<<" ring_trigger="<<s.passed_first28<<" hit_trigger="<<s.hit28
            <<" max_age="<<s.max_age28<<" max_group="<<s.largest28
            <<" first_report_ms="<<first_report<<" burst="<<o.burst27<<" fill="<<o.fill27
            <<" burst_groups27="<<s.burst_groups27<<" burst_extra27="<<s.burst_extra27<<" burst_waste27="<<s.burst_waste27
            <<" ladder_tests="<<s.outcome.ladder_tests<<" closure_tests="<<s.outcome.closure_tests
            <<" useful_s="<<double(s.tested-s.burst_waste27)*1000./(std::max)(1.,wall)
            <<" tests_per_row="<<double(s.tested)/(std::max)(L(1),s.retired)
            <<" prp_h2d_ms="<<d.h2d<<" prp_kernel_ms="<<d.kernel<<" prp_d2h_ms="<<d.d2h
            <<" kernel="<<o.kernel26<<" prp_wait="<<o.spin26<<" tail26="<<tail26<<" dense="<<o.dense
            <<" prp_valid_ms="<<d.host26[0]<<" prp_stage_ms="<<d.host26[1]<<" prp_issue_ms="<<d.host26[2]
            <<" prp_sync_ms="<<d.host26[3]<<" prp_post_ms="<<d.host26[4]<<" prp_dll_ms="<<d.host26[5]
            <<" spot_n="<<spot<<" spot_ms="<<spot_ms;
        for(int i=0;i<4;i++)std::cerr<<" bin"<<i<<"_calls="<<sizes[i].calls<<" bin"<<i<<"_tests="<<sizes[i].tests<<" bin"<<i<<"_ms="<<sizes[i].elapsed;
        std::cerr<<" selected_hash="<<selected_hash
            <<" sieve_ms="<<sieve<<" extra_ms="<<extra_ms<<" rank_ms="<<rank_ms<<" rank_wait_ms="<<rank_wait
            <<" audit_ms="<<audit<<" prp_ms="<<prp_time<<" pack_ms="<<s.prepare_ms
            <<" pack_wait_ms="<<s.exposed_ms<<" check_wait_ms="<<checks.wait_ms
            <<" wall_ms="<<wall<<" gross_ms="<<gross<<" prp_s="<<s.tested*1000./(std::max)(1.,wall)
            <<" gross_prp_s="<<s.tested*1000./(std::max)(1.,gross)
            <<" device_path_s="<<s.tested*1000./(std::max)(1.,prp_time)
            <<" admitted_s="<<s.retired*1000./(std::max)(1.,wall)
            <<" cancelled="<<int(s.outcome.cancelled||interrupted)<<"\n";
    };
    auto last=start,stop_check=start;
    L live_retired29=0,live_tests29=0;
    auto watch=[&](){
        if(!requested28.load()&&ms(stop_check)>=50){
            stop_check=Time::now();
            if(std::ifstream("STOP").good()){
                if(!o.drain28)interrupted=1;
                else{
                    stop_at=ms(start);
                    stop_retired29=live_retired29;stop_tests29=live_tests29;
                    requested28.store(true);
                    std::cerr<<"[x28-drain] stop_at_ms="<<stop_at<<" mode="<<o.drain28<<"\n";
                    if(supply)supply->shutdown();
                }
            }
        }
        if(supply)supply->check();
        if(post)post->collect(publish30);else checks.poll();
    };
    auto progress=[&](const Stats& s){
        live_retired29=s.retired;live_tests29=s.tested;
        watch();
        if(ms(last)>=2000){print(s,"[x18-progress]");last=Time::now();}
    };
    if(overlap){
        auto screen=[&](Frame25& f,U* ptr){
            const auto stamp=Time::now();
            Timeline25::Call busy(timeline,1);
            require(!d.dll.mark(d.plan,f.at,o.rows,ptr,f.tm),"T25 sieve");
            f.sieve=ms(stamp);
        };
        auto grade=[&](Prepared25& plan,Span25 bitmap){
            if(o.audit&&!plan.frame.ordinal){
                const auto t=Time::now();
                audit25(g,o,primes,plan.frame.at,bitmap);
                plan.audit=ms(t);
            }
            select25(g,o,model,cfg,bitmap,plan);
        };
        supply=std::make_unique<Supply25>(o.plans,o.start,o.rows,size_t(g.stride)*o.rows,
                                         d.hosts,screen,grade);
    }else launch();
    Stats all;
    if(o.active){
        auto next=[&](Slot& x){
            if(cursor==current.chosen.rows.size()&&!acquire())return false;
            x.index=current.at+current.chosen.meta.at(cursor).row;
            x.row=std::move(current.chosen.rows.at(cursor++));return true;
        };
        auto next25=[&](Slot& x,U* words,bool wait)->int{
            if(requested28.load())return -1;
            if(cursor==batch25.slots.size()){
                int state=0;
                const auto stamp=Time::now();
                do{
                    state=supply->take(batch25,wait);
                    if(!state&&wait){watch();poll(cfg);if(requested28.load())return -1;}
                }while(!state&&wait);
                if(wait)starved+=ms(stamp);
                if(state<=0)return state;
                const auto& f=batch25.frame;
                require(f.ordinal==consumed,"T25 FIFO");
                if(o.audit&&!consumed)
                    std::cerr<<"[x18-audit] base_depth="<<o.depth<<" first_last=PASS\n";
                ++consumed;cursor=0;
                sieve+=f.sieve;dense_ms+=f.tm[0];bucket_ms+=f.tm[1];read_ms+=f.tm[2];
                rank_ms+=batch25.rank;stage+=batch25.stage;audit+=batch25.audit;
                rank_wait=starved;
                accepted+=batch25.slots.size();
                score_sum+=batch25.probability;test_sum+=batch25.expected;live_sum+=batch25.live;
                selected_hash=(selected_hash*1099511628211ull)^batch25.fp;
            }
            const U pitch=g.bits/32;
            x=std::move(batch25.slots[cursor]);
            std::memcpy(words,batch25.bases.data()+cursor*pitch,pitch*sizeof(U));
            ++cursor;
            return 1;
        };
        auto send=[&](const std::vector<U>& words,U n,std::vector<uint8_t>& flags,U lane=0,bool collect=false){
            void* handle=lane?d.second27:d.prp;
            if(!collect){
                require(words.size()==size_t(n)*(g.bits/32),"packed plane size");
                flags.assign(n,255);
                const auto before=Time::now();
                {
                    Timeline25::Call busy(timeline,2u<<lane);
                    require(!d.dll.submit(handle,g.bits,n,words.data(),flags.data()),"X18 PRP kernel");
                }
                elapsed27[lane]=ms(before);
                if(o.flights27==2)return;
            }
            // Only the owner executes this part, after future::get in dual mode.
            d.sample(handle);prp_sum+=elapsed27[lane];
            if(o.kernel26==4){
                scalar_grids29+=n/grid+unsigned(n%grid>=8192u);
                scalar_tests29+=n-(n%grid<8192u?n%grid:0u);
            }
            auto& bin=sizes[n<256?0:n<1024?1:n*100<99*grid?2:3];
            ++bin.calls;bin.tests+=n;bin.elapsed+=elapsed27[lane];
            if(first_batch[lane]&&o.audit){
                auto probe=Time::now();
                const U count=(std::min)(n,U(33)),stride=g.bits/32;
                for(U j=0;j<count;++j){
                    U i=count==1?0:U(L(n-1)*j/(count-1));
                    mpz_class cand;mpz_import(cand.get_mpz_t(),stride,-1,sizeof(U),0,0,words.data()+size_t(i)*stride);
                    require(oracle(cand)==flags[i],"T26 first batch GMP mismatch");
                }
                spot+=count;spot_ms+=ms(probe);
                std::cerr<<"[x26-audit] first_batch_gmp="<<count<<" lane="<<lane<<" errors=0\n";
            }
            first_batch[lane]=false;
        };
        if(overlap)all=pipeline25(cfg,g.bits/32,o.active,grid,send,next25,emit,progress);
        else if(o.pipeline)all=pipeline24(cfg,g.bits/32,o.active,grid,send,next,emit,progress);
        else all=reservoir(cfg,g.bits/32,o.active,grid,send,next,emit,progress);
    }else{
        while(!interrupted&&acquire()){
            auto& chosen=current.chosen;
            auto r=x16rings::run(chosen.rows,[&](const auto& numbers,auto& flags){
                d.verify(numbers,flags);
                if(o.kernel26==4){
                    const size_t n=numbers.size();
                    scalar_grids29+=n/grid+unsigned(n%grid>=8192u);
                    scalar_tests29+=n-(n%grid<8192u?n%grid:0u);
                }
                all.physical+=(numbers.size()+grid-1)/grid;all.full+=numbers.size()/grid;
                all.near_full+=numbers.size()/grid+((numbers.size()%grid)*100>=99*grid);
                checks.poll();
            },cfg);
            all.tested+=r.tests;all.calls+=r.batches;all.submit_ms=d.prp_ms;
            if(r.cancelled){all.outcome.cancelled=true;break;}
            all.outcome.dropped+=r.dropped;all.outcome.provisional_drops+=r.provisional_drops;
            all.outcome.provisional_low+=r.provisional_low;
            for(const auto& gap:r.gaps)if(gap.merit>=o.report){
                Slot x;x.index=current.at+chosen.meta.at(gap.row).row;x.row.origin=chosen.rows.at(gap.row).origin;
                emit(x,gap);
            }
            all.retired+=chosen.rows.size();all.inserted=all.retired;
            progress(all);
        }
    }
    if(requested28.load()){
        all.outcome.cancelled=true;
        if(!interrupted)require(all.inserted==all.retired+all.skipped28&&all.closed28==all.mature28,"T28 drain ledger");
    }
    if(supply){
        supply->shutdown();supply->check();
        auto q=supply->snapshot();
        if(!interrupted&&!all.outcome.cancelled)
            require(q.marked==o.plans&&q.ranked==o.plans&&!q.queue&&cursor==batch25.slots.size(),"T25 incomplete drain");
    }
    if(future.valid())future.get();
    if(post){
        post->drain(publish30);
        require(post->posted==all.deferred30&&reported+post->drops==post->completed,"T30 missing verification");
        all.outcome.dropped+=post->drops;
        all.outcome.rescued+=post->rescued;all.outcome.passed+=post->passed;
        if(!interrupted)require(all.outcome.dropped+all.outcome.rescued+all.outcome.passed==all.retired,"T30 final accounting");
    }else{
        const auto tc=Time::now();checks.drain();tail_check30=ms(tc);
    }
    if(!interrupted&&!all.outcome.cancelled)
        require(consumed==o.plans&&accepted==all.retired,"missing plan or row");
    if(o.deep10)require(!extra.close(),"X18 extra cleanup");
    require(rescued_report+empty_report==reported,"missing report classification");
    require(!d.release(),"cleanup failed");
    if(requested28.load()&&!interrupted){
        require(checks.completed==checks.queued,"T28 pending reports");
        std::cerr<<"[x28-drained] inserted="<<all.inserted<<" retired="<<all.retired<<" skipped="<<all.skipped28<<" checked="<<(post?post->completed:checks.completed)<<"\n";
    }
    print(all,"[x18-total]");
    return interrupted||all.outcome.cancelled?130:0;
}


} // namespace x16
int main(int argc,char** argv){
    try{
        std::signal(SIGINT,x16::stop);std::signal(SIGTERM,x16::stop);
        x16::Options options;options.parse(argc,argv);
        return x16::run(options);
    }catch(const std::exception& e){std::cerr<<"[x16-failed] "<<e.what()<<'\n';return 1;}
}
