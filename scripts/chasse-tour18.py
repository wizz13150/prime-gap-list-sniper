"""T31 launcher for Sniper T30, independent integer search. No node, launcher, RPC, network, or wallet interaction."""
from pathlib import Path
import math,sys,os,argparse,re,subprocess as sp,hashlib,time,json,signal
if hasattr(sys, 'set_int_max_str_digits') and 0 < sys.get_int_max_str_digits() < 5500:
    sys.set_int_max_str_digits(5500)  # 4933 digits at 16384 bits, CRT and verified endpoints.
S=Path(__file__).resolve().parent
def need(test,msg):
    if not test:raise ValueError(msg)
def sha(f):
    m=hashlib.sha256()
    with f.open('rb') as src:
        for buf in iter(lambda:src.read(1048576),b''):m.update(buf)
    return m.hexdigest().upper()
M35={
    'm35-2560': (2539, 21, 70000, 48, '25D726E344CA1723AEF3B713D7FFEF65E1624ED3C5AD5A78C3074C64EEF6A47C'),
    'm35-2560-30030': (2539, 21, 70000, 48, 'C9F6D09E1A856F333B063CF514367AE906D8751C66CF82B9E5D5E49B06350C15'),
    'm35-2816': (2800, 16, 77000, 40, '77554E6F4E2A160D7F13608D04541CCA369FF10F430D9AFFCF155D72FC97C1FA'),
    'm35-2816-30030': (2800, 16, 77000, 40, 'FCB9A347271FC1993EBD58637D21E3FD71DFCCD09A131F2F8C1456951733B020'),
    'm35-3072': (3053, 19, 84000, 31, 'FC69B9E4460BFE4F88DA6E0ACBF2C811CE14E1660BA11EBB874F0FB81FF6A8DC'),
    'm35-3072-30030': (3053, 19, 84000, 31, '19C970D0C94E6FB5A4A27435FC1C7E93F7269695295E4D0EBA521D4EEB2FB746'),
    'm35-3328': (3310, 18, 99180, 53, '012017C83DA03A5E652F64CB0C0B63488E7B550DE34D1E45EA58B809FEA5727B'),
    'm35-3328-30030': (3310, 18, 99180, 53, '8AE45072128CCF3E88A1D44832A10E1FADB40B71BE8E7435C7785002AE2FAF50'),
}
T21='E4686A113F526DB5CE7BAB69042E19BC0729F4875B330C3A80AE8255058CC6E9'
T22='2FAE6EC21472E590AB91244E91A0B489FC3D657C3A04839025B62BA30E2EDBAA'
LEGACY=set(['228-2310','228-30030','230-2310','230-30030','231','439','277-2310','277-30030','301-2310','301-30030','324-2310','324-30030',*M35])
T30='3F7CDD05A0AEE6D9D7F1FBA36EFB1BF2F92BC96CE3C64685AC6C8BF5BC09FD9B'
def profile_name(key):
    if key in LEGACY or (re.fullmatch(r'(?:libre|record|riche|haut|roue)-[1-9][0-9]{2,4}',key) and 512<=int(key.split('-')[1])<=16384):
        return key
    raise argparse.ArgumentTypeError('expected libre-N, record-N, haut-N, optional roue-N or riche-N, 512 <= N <= 16384, or a known legacy profile')
def obtain_free(key):
    import runpy
    # Embeddable Python does not put the script directory on sys.path.
    factory=runpy.run_path(str(S/'profil-libre.py'))['obtain']
    mode,bits=profile_name(key).split('-')
    return factory(int(bits),mode)
def get_profile(key):
    if key.startswith(('libre-','record-','riche-','haut-','roue-')):
        meta,path=obtain_free(key)
        return meta['shift'],meta['head_bits'],path
    if key in M35:
        s,h,w,_,pin=M35[key]
        path=S/'modele-tour20'/(key+'.txt')
        need(sha(path)==pin,'CRT version')
        return s,h,path
    k=int(key.split('-')[0]);d=int(key.split('-')[1]) if '-' in key else 30030
    s,h,w={228:(2017,31,60000),230:(2038,10,60000),231:(2048,256,70000),439:(4352,256,140000),277:(2539,21,75832),301:(2800,16,83416),324:(3053,19,90996)}[k]
    folder=S/('modele-tour19' if k in (277,301,324) else 'modele-tour18' if k<231 else 'modele-tour16')
    return s,h,folder/f'crt-s{s}-k{k}-w{w}-d{d}.txt'
def check_geometry(crt,shift,h,H,rows,plans):
    need(crt.stat().st_size<16384,'CRT')
    lines=crt.read_text(encoding='ascii').strip().splitlines()
    need(len(lines)==5 and lines[0].strip()=='|== ChineseSet ==|','format')
    nums=[int(q.split(':')[1]) for q in lines[1:]]
    k,width,count,offset=nums
    need(2<=k<=shift<=16383 and 3<=width<=1048576 and 1<=count<=(width+1)//2,'CRT size')
    primes=[];p=2
    while len(primes)<k:
        if all(p%q for q in primes if q*q<=p):primes.append(p)
        p+=1
    P=math.prod(primes)
    bottom=H<<shift
    first=((bottom+P-1)//P)*P+offset
    last=first+(rows*plans-1)*P+width
    need(H.bit_length()==h and 0<=offset<P and last<=bottom+(1<<shift),'campaign exceeds arithmetic interval')
    live=bytearray(b'\1')*width
    for p in primes:
        start=(-first)%p;live[start::p]=bytes(len(range(start,width,p)))
    need(sum(live)==count and first.bit_length()==(last-1).bit_length()==h+shift,'ranks or width')
    return first,P,width,primes[-1]
def runtime(run,alt,deep,wide=False,extra3328=False,free=False,need22=False):
    folder=run/'x091/bin';f=run/'x091.sha256'
    version=(run/'x18.source').read_text(encoding='ascii').strip()
    need(version==T30,'use the dedicated T30 Sniper build from construire-tour30.py')
    need(not alt and not deep,'T30 does not load optional T18 modules')
    need(0<f.stat().st_size<65536,'manifest')
    got=set()
    for line in f.read_text(encoding='ascii').splitlines():
        m=re.fullmatch(r'([A-F0-9]{64})\s+([A-Za-z0-9_.+-]+\.(?:dll|exe))',line,re.I)
        need(m and m[2].lower() not in got and sha(folder/m[2])==m[1].upper(),'binary identity')
        got.add(m[2].lower())
    want={'x091-record.exe','gapminer-cuda.dll','libgmp-10.dll','libwinpthread-1.dll'}
    if alt:want.add('x18-prp.dll')
    if deep:want.add('x18-sieve.dll')
    need(want<=got,'missing runtime or extension')
    return (folder/'x091-record.exe').resolve()
def load_catalog(path):
    if path is None:return None
    need(0<path.stat().st_size<100000000,'catalog size')
    entries={}
    with path.open('r',encoding='utf-8-sig') as source:
        for line in source:
            words=line.replace(',',' ').split()
            if not words or words[0].startswith('#'):continue
            if not entries and not words[0].isdigit():continue
            need(len(words)>=2 and len(line)<4096,'invalid merits.txt')
            g,m=int(words[0]),float(words[1])
            need(g>0 and (g==1 or g%2==0) and m>0 and math.isfinite(m) and g not in entries,'invalid or duplicate merit')
            entries[g]=m
    need(len(entries)>=140105,'incomplete local catalog, omit --liste instead')
    return entries
class Records:
    def __init__(self,path,geometry,catalog,nrows):
        self.path=path;self.first,self.period,self.width,self.last_prime=geometry
        self.nrows=nrows;self.offset=0;self.ids=set();self.catalog=catalog
        self.gaps=path.with_name('gaps.tsv');self.gaps.touch(exist_ok=False)
        self.records=path.with_name('pgl-candidats.tsv')
        if catalog:self.records.touch(exist_ok=False)
    def take(self,final=False):
        if not self.path.exists():
            need(not final,'missing results file')
            return len(self.ids)
        with self.path.open('rb') as f,self.gaps.open('a',encoding='ascii') as dest:
            f.seek(self.offset)
            while True:
                line=f.readline(32001)
                if not line:break
                need(len(line)<=32000,'overlong record')
                if not line.endswith(b'\n'):
                    need(not final,'partial record')
                    break
                a=json.loads(line);idx=int(a['row'])
                p=int(a['left']);q=int(a['right']);m=(q-p)/math.log(p)
                origin=self.first+self.period*idx
                need(idx not in self.ids and 0<=idx<self.nrows and a['rechecked']==1 and q-p==int(a['length']) and
                     p<=origin+self.width//2<q and origin==int(a['origin']) and math.isclose(m,a['merit'],rel_tol=1.e-13),'record')
                short=a['short']
                anchor=origin+self.width//2+1
                unit=math.gcd(anchor,self.period)
                divisor=self.period//unit
                if unit>1 and divisor<=4294967295:
                    coeff,offset=anchor//unit,anchor-p
                    suffix='/'+str(divisor) if divisor>1 else ''
                    need(0<offset<q-p and coeff*unit-offset==p and
                         short==f'{coeff}*{self.last_prime}#{suffix}-{offset}','short form mismatch')
                else:need(short=='','unrecognized legacy short form')
                row=f'{q-p}\t{m:.17g}\t{p}\n'
                dest.write(row[:-1]+'\t'+short+'\n');dest.flush()
                if self.catalog and m>self.catalog.get(q-p,-1):
                    with self.records.open('a',encoding='ascii') as out:out.write(row)
                    print('PGL candidate',q-p,format(m,'.8f'),'row',idx,flush=True)
                self.ids.add(idx);self.offset=f.tell()
        return len(self.ids)
from contextlib import contextmanager
@contextmanager
def observe25(path):
    """Optional passive readings. Never queried during --prepare."""
    if os.environ.get('SNIPER_T25_TRACE','0')!='1':
        yield
        return
    import shutil
    cli=shutil.which('nvidia-smi.exe') or shutil.which('nvidia-smi')
    need(cli,'SNIPER_T25_TRACE=1 requires nvidia-smi')
    gpu=os.environ.get('SNIPER_T25_INDEX','0')
    need(gpu.isdecimal(),'SNIPER_T25_INDEX is a physical device index')
    with (path/'gpu.csv').open('xb') as f:
        mon=sp.Popen([cli,'-i',gpu,'--query-gpu=timestamp,utilization.gpu',
                      '--format=csv,noheader,nounits','-lms','250'],stdin=sp.DEVNULL,
                     stdout=f,stderr=sp.STDOUT,creationflags=getattr(sp,'CREATE_NO_WINDOW',0))
        start=time.time()
        try:
            yield
        finally:
            end=time.time()
            stopped=mon.poll()
            if stopped is None:
                try:mon.terminate()
                except OSError:pass
                try:mon.wait(timeout=3)
                except sp.TimeoutExpired:
                    mon.kill();mon.wait()
            f.flush()
            (path/'gpu-clock.json').write_text(json.dumps(dict(start=start,end=end,index=gpu,early_exit=stopped)),encoding='ascii')
            if stopped is not None or not f.tell():print('WARNING: nvidia-smi trace incomplete',flush=True)


# T30, static break-even estimate for our RTX 3090 / 1500 MHz, k1.
# This code only chooses among certified T26 prime tables. No device discovery.
_PI27 = {100000:9592, 1000000:78498, 10000000:664579,
         100000000:5761455, 1000000000:50847534}


def _rate27(bits):
    # T26 isolated call_s anchors, log interpolation on the PRP storage tier.
    from math import log
    pitch = max(1024, ((bits + 255) // 256) * 256)
    if pitch > 4608:
        pitch = ((pitch + 1023) // 1024) * 1024
    anchors = ((1024,1168220), (2048,173045), (4608,14502),
               (8192,2752), (16384,350))
    for (lo, a), (hi, b) in zip(anchors, anchors[1:]):
        if pitch <= hi:
            return a * (b/a)**(log(pitch/lo)/log(hi/lo))
    raise ValueError('T30 bit width')


def _cost27(bits, rows, select, plans, depth, rate=None, share=.25, init=1.,
            target=35., width=None):
    """Seconds per plan and selection sensitivity. Not a measured yield."""
    from math import ceil, log, sqrt
    from statistics import NormalDist
    if not (512 <= bits <= 16384 and rows >= 1 and 1 <= select <= 512 and plans >= 1):
        raise ValueError('T30 depth model domain')
    if width is None:
        width = (4*ceil(875*bits/128) if bits < 3328
                 else 4*ceil(43*(bits*log(2)+log(.75))/4))
    if rate is None:
        rate = _rate27(bits)
    n = (rows+select-1)//select
    lnp = (bits-.5)*log(2)
    per = lnp/(1.781072417990198*log(depth))
    prime_part = (_PI27[depth]-9592)/(50847534-9592)
    visits = log(log(depth)/log(1e5))/log(9/5)
    area = (rows/262144)*(width/28000)
    bucket = (5.557/96)*(share*prime_part + (1.-share)*area*visits)
    fixed = (6.487/96)*area
    setup = init*_PI27[depth]/50847534/plans
    prp = n*per/rate
    # Conditional Gaussian tilt for a target interval empty of primes.
    # This sensitivity is only used as a guard against lowering depth.
    eff = 1.
    if n < rows:
        phi = NormalDist()
        z = phi.inv_cdf(n/rows)
        def quality(d):
            var = target*1.781072417990198*max(0.,log(d)-log(lnp))/lnp
            return phi.cdf(z+sqrt(var))
        eff = quality(depth)/quality(1e9)
    return dict(depth=depth, tests=per, prp_s=prp, bucket_s=bucket,
                fixed_s=fixed, setup_s=setup, relative_quality=eff,
                cost=(prp+bucket+fixed+setup)/eff)


def depth27(bits, rows, select, plans, target=35., width=None):
    # Only reduce if the modeled cost improves by >=5% under both scenarios.
    # At select>1 no change of depth can guarantee identical ranked rows.
    scenarios = ((.25, 1.), (0., .5))
    choices = list(_PI27)
    ratios = {d:0. for d in choices}
    for share, init in scenarios:
        costs = {d:_cost27(bits, rows, select, plans, d, share=share, init=init,
                           target=target, width=width)['cost'] for d in choices}
        for d in choices:
            ratios[d] = max(ratios[d], costs[d]/costs[1000000000])
    best = min(choices, key=lambda d: (ratios[d], -d))
    return best if ratios[best] <= .95 else 1000000000


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--run',type=Path);p.add_argument('--out',type=Path);p.add_argument('--prepare',action='store_true')
    p.add_argument('--profile',type=profile_name,metavar='libre-N|record-N|haut-N|roue-N|riche-N',
                   default='m35-2560' if (S/'modele-tour20/m35-2560.txt').is_file() else 'libre-2560',
                   help='libre-N, record-N, haut-N, optional roue-N or riche-N for every integer N from 512 through 16384, or a legacy profile')
    p.add_argument('--first',type=int);p.add_argument('--campaigns',type=int,default=1,help='0 continues until STOP or end of domain')
    p.add_argument('--plans',type=int);p.add_argument('--rows',type=int)
    p.add_argument('--active',type=int);p.add_argument('--batch',type=int)
    p.add_argument('--flights',type=int,choices=(1,2),default=1,help='independent PRP streams in the overlapping pipeline')
    p.add_argument('--focus',nargs='?',const=6,type=int,default=0,help='exclusive suffix from ring 2..9, bare flag selects ring 6')
    p.add_argument('--zone',action='store_true',help='use the pinned merit zone on a supported record profile')
    p.add_argument('--span31',type=int,choices=(36,),help='record-4608 --zone only, experimental 36 ln p width')
    p.add_argument('--async-checks',action='store_true',help='offload complete GMP finish, walks and interior to an independent FIFO')
    p.add_argument('--check-depth',type=int,default=1000000,help='independent CPU sieve for verification only, 1000000..1000000000')
    p.add_argument('--check-threads',type=int,default=0,help='independent GMP interior workers, 0 retains T28')
    p.add_argument('--lead',type=int,default=0,help='give the first N admissions of every plan four times the priority quota')
    p.add_argument('--priority',type=int,default=0,help='prioritize survivors with growing groups, 1..250 per mille, 0 keeps T27 FIFO')
    p.add_argument('--drain',choices=('off','mature','all'),help='on STOP finish mature rows (priority default), every inserted row, or stop promptly')
    p.add_argument('--burst',type=int,default=1,help='tests per mature row, 1..64')
    p.add_argument('--fill',type=int,default=1,help='max tests per row to fill underfull submissions, 1..64')
    p.add_argument('--depth',type=lambda x: 0 if x=='auto' else int(x) if int(x)>0 else -1,choices=[0,100000,1000000,10000000,100000000,1000000000])
    p.add_argument('--workers',type=int);p.add_argument('--select',type=int)
    p.add_argument('--rescue',type=int);p.add_argument('--report',type=float)
    p.add_argument('--strict',action='store_true');p.add_argument('--audit',action='store_true')
    p.add_argument('--prp-tpi','--tpi',dest='prp_tpi',type=int,choices=(4,8,16,32),default=0)
    p.add_argument('--prp-grid',type=int,default=0,help='physical cap, default follows the storage width')
    p.add_argument('--native-small',action='store_true',help='allow 512 and 768 native pitches')
    p.add_argument('--dense',type=int,choices=(0,1,2,3),default=0,help='0 classic, 1 inverse, 2 strips, 3 tiled transpose')
    p.add_argument('--kernel',type=int,choices=(1,2,3,4),default=1,help='1 CGBN, 2 scalar T26, 3 cooperative square, 4 scalar T30 at >=8192 with TPI4 fallback')
    p.add_argument('--prp-wait',type=int,choices=(0,1),default=0,help='0 blocking, 1 active event wait')
    p.add_argument('--pipeline',action='store_true',help='indexed queue, requires wave=1 and growth=1')

    p.add_argument('--liste',type=Path)
    p.add_argument('--growth',type=float,help='T22 wave growth from 1 to 1.5')
    p.add_argument('--prefilter',type=int,help='T22 weighted first pass 1..32, 1 disables it')
    p.add_argument('--wave',type=int,help='initial PRP count per row and per restart')
    p.add_argument('--target',type=float,help='selection merit, independent of report')
    a=p.parse_args();catalog=load_catalog(a.liste)
    extended=a.profile.startswith(('record-','riche-','haut-','roue-'))
    free=extended or a.profile.startswith('libre-')
    zones={1024: (210, 37, '14570FD19BF34229D990C33A13531269EC96A9ABE5AB787CA7B701F09D62E281'), 1280: (210, 169, '2A57A91B6911093371F3EA51373F568512541ABC1447B6C83DA9B8954762CF50'), 1920: (210, 187, 'CF312B9A3650AECFB3335B54678D17EBEACD965BDA75EE30509432B347B4D6DC'), 2560: (210, 121, 'CA076BFF73BB672974021A815CA273241A6D805C24B583FB8F7E46A09CC7107C'), 4608: (2310, 199, '74DA8FF04C97D954B13F9693B9D17B01C0D160BB0FB63DEFCDF8CE0ED239DA22'), 16384: (2310, 817, '2C2D578ADC8DA933C5A4685C513F48FBC3527861DCA40FABB1C49DBFA72BCB5F')}
    need(not a.zone or a.profile in {'record-'+str(b) for b in zones},'unsupported record profile for --zone')
    need(not a.span31 or (a.zone and a.profile=='record-4608'),'--span31 requires record-4608 --zone')
    if free:
        if a.zone:
            import runpy
            bits=int(a.profile.split('-')[1])
            div,phase,pin=zones[bits]
            gen=runpy.run_path(str(S/'profil-libre.py'))
            shape,period=gen['campaign'](bits,'record')
            base='zones30' if bits in (4608,16384) else 'zones31'
            suffix=''
            if a.span31:
                base='zones31';suffix='-36'
                shape['width']=4*math.ceil(36*(bits*math.log(2)+math.log(.75))/4)
                pin='20A09FF97B416885AA918BF8EDC825E97656412E15A3CB612CDE8536C3B595DC'
            cfg,body=gen['materialize'](shape,period,div,phase)
            crt=S/base/(a.profile+suffix)/'crt.txt'
            info=crt.with_name('profil.json')
            need(crt.stat().st_size==len(body) and info.stat().st_size<8192 and sha(crt)==pin and crt.read_bytes()==body and
                 info.read_bytes()==gen['encode'](cfg),'T30 targeted profile mismatch')
            if a.target is None:a.target=22. if bits==16384 else 30.
            if a.report is None:a.report=22.
            if a.select is None:a.select=300 if bits>=4608 else cfg['select']
        else:cfg,crt=obtain_free(a.profile)
        shift,h=cfg['shift'],cfg['head_bits']
        if a.plans is None and a.rows is not None and 1<=a.rows<=1048576:
            # Stay within the same high-word domain when resizing a plan.
            a.plans=cfg['plans']*cfg['rows']//a.rows
        for field in ('target','select','wave','plans','report','batch','rows','workers','active','depth','rescue'):
            if getattr(a,field) is None:setattr(a,field,cfg[field])
    else:
        shift,h,crt=get_profile(a.profile)
        for field,value in (('workers',6),('active',8192),('depth',1000000000),('rescue',4)):
            if getattr(a,field) is None:setattr(a,field,value)
    if a.growth is None:a.growth=1. if a.pipeline else (cfg['growth'] if extended else 1.15)
    if a.prefilter is None:a.prefilter=cfg['prefilter'] if extended else 1
    high=free or a.profile in M35
    if a.target is None:a.target=35. if high else 42.7342
    if a.select is None:a.select=50 if high else 12
    if a.wave is None:a.wave=1 if high else 6
    if high:
        if not free and a.plans is None:a.plans=M35[a.profile][3]
        if a.report is None:a.report=30.

    wide=shift+h in (2560,2816,3072,3328)
    if a.batch is None:a.batch=4096 if shift+h in (2816,3072,3328) else 8192
    if a.report is None:a.report=22. if wide else 18.
    if a.plans is None:a.plans=5 if a.profile=='439' else 28
    if a.rows is None:a.rows=32768 if a.profile=='439' else 262144
    H=a.first if a.first is not None else (1<<(h-1))
    need(1<=a.rows<=1048576 and a.plans>0 and a.campaigns>=0 and 1<=a.select<=512 and 1<=a.prefilter<=32 and 1.<=a.growth<=1.5 and 1<=a.workers<=64 and
         1<=a.rescue<=100 and 6<=a.batch<=32768 and 0<=a.active<=262144 and 1<=a.target<=1000 and 0<=a.report<=a.target and 1<=a.wave<=a.batch,'plan parameters')
    need(H>0 and H.bit_length()==h and H+a.campaigns<=1<<h,'high limb range exhausted')
    if a.depth==0:
        a.depth=depth27(shift+h,a.rows,a.select,a.plans,a.target,cfg['width'] if free else None)
        print('T30 automatic depth',a.depth,flush=True)
    need(not a.async_checks or a.pipeline and not a.strict and a.report>0,'--async-checks needs fast pipeline with a positive report threshold')
    need(1000000<=a.check_depth<=1000000000 and (a.async_checks or a.check_depth==1000000),'--check-depth needs --async-checks, domain 1000000..1000000000')
    need(0<=a.check_threads<=64,'--check-threads 0..64')
    if a.focus:
        need(a.pipeline and 2<=a.focus<=9 and a.flights==1 and a.fill==1 and a.burst==1,'--focus requires --pipeline, ring 2..9, one flight, fill and burst 1')
        if not a.priority:a.priority=25
        if not a.prp_grid:a.prp_grid=a.batch
        need(a.prp_grid==a.batch,'--focus requires batch = grid')
    if a.kernel==4:
        need(1024<=shift+h<=1280 and a.prp_tpi in (0,4),'kernel 4 requires 1024..1280 live bits and TPI 4 fallback')
        a.prp_tpi=4
        if not a.prp_grid:a.prp_grid=32768 if a.batch>=32768 else 16384 if a.batch>=16384 else 8192
        need(a.prp_grid>=8192,'kernel 4 requires grid >=8192')
        if a.run:need((a.run/'x29.mode').read_text(encoding='ascii').strip()=='full','kernel 4 requires the full CUDA build')
    need(0<=a.lead<=(a.rows+a.select-1)//a.select and (not a.lead or a.priority),'--lead needs --priority and must fit the plan')
    if a.drain is None:a.drain='mature' if a.priority else 'off'
    a.drain=('off','mature','all').index(a.drain)
    need(0<=a.priority<=250 and (not a.priority or a.burst==1),'use either --priority 1..250 or --burst')
    need(a.pipeline or not (a.priority or a.drain),'--priority and --drain require --pipeline')
    need(1<=a.burst<=64 and 1<=a.fill<=64,'burst/fill 1..64')
    need(a.pipeline or a.burst==a.fill==a.flights==1,'flights/burst/fill require --pipeline')
    need(a.flights<2 or a.active>=2*a.batch,'--flights 2 requires active >= 2*batch')
    alt=deep=False
    pitch=max(512 if a.native_small else 1024,((shift+h+255)//256)*256)
    base_tpi=8 if pitch<1024 else 32 if pitch>4608 else (8 if pitch%512 else 16)
    tpi=a.prp_tpi or base_tpi
    need(tpi==base_tpi or (pitch<=2048 and tpi in (4,8)) or (4608<pitch<=8192 and tpi==16) or (pitch==4608 and tpi==8),'unsupported TPI for storage width')
    need(a.kernel!=2 or pitch<=1280,'kernel 2 requires storage 512..1280')
    need(a.kernel!=3 or pitch>=1024,'kernel 3 requires storage 1024..16384')
    if a.kernel==2:tpi=1
    grid=a.prp_grid or (8192 if pitch<2816 else 4096 if pitch<3584 else 2048 if pitch<=6144 else 1024)
    if a.prp_grid:
        need(256<=grid<=(32768 if pitch<8192 else 8192)
             and not (grid&(grid-1)) and grid<=a.batch,'unsupported grid or batch smaller than grid')
    need(not a.pipeline or (a.active and a.wave==1 and a.growth==1.),'pipeline requires active>0, wave=1, growth=1')
    need22=extended or shift+h<2048 or a.select>50 or a.prefilter!=1 or a.growth!=1.15
    exe=runtime(a.run,alt,deep,wide,shift+h==3328,free,need22) if a.run else None
    check_geometry(crt,shift,h,H,a.rows,a.plans)
    if free:
        need(sha(crt)==cfg['crt_sha256'],'libre CRT changed')
        print('LIBRE','storage',pitch,'k',cfg['k'],'divisor',cfg['divisor'],'phase',cfg['phase'],
              'rows',a.rows,'grid',grid,'tpi',tpi,'pipeline',int(a.pipeline),'dense',a.dense,'ranks',cfg['ranks'],'depth',a.depth,'prefilter',a.prefilter,'growth',a.growth,flush=True)
    print('PROFILE',a.profile,'bits',shift+h,'shift',shift,'width',int(crt.read_text(encoding='ascii').splitlines()[2].split(':')[1]),'select',a.select,'wave',a.wave,'active',a.active,'rescue',a.rescue,'target',a.target,'plans',a.plans,'head_bits',h,'batch',a.batch,'report',a.report,'first',H,'remaining',2**h-H,'CRT',sha(crt),flush=True)
    modes={}
    for name in ('OVERLAP','BUCKET'):
        v=os.environ.get('SNIPER_T25_'+name) or '1'
        need(v in ('0','1'),'invalid SNIPER_T25_'+name)
        modes[name]=int(a.pipeline and v=='1')
    tail=os.environ.get('SNIPER_T26_TAIL') or '1'
    need(tail in ('0','1'),'invalid SNIPER_T26_TAIL')
    need(a.flights<2 or modes['OVERLAP'],'--flights 2 needs SNIPER_T25_OVERLAP=1')
    need(modes['OVERLAP'] or not (a.priority or a.drain),'T30 queue needs SNIPER_T25_OVERLAP=1')
    print('T30 async_checks',int(a.async_checks),'check_depth',a.check_depth,flush=True)
    print('T30 focus',a.focus,'check_threads',a.check_threads,'hybrid_threshold',8192 if a.kernel==4 else 0,flush=True)
    print('T30 priority',a.priority,'drain',a.drain,'lead',a.lead,flush=True)
    print('T30 flights',a.flights,'burst',a.burst,'fill',a.fill,flush=True)
    modes['TAIL']=int(a.pipeline and tail=='1')
    print('T30 kernel',a.kernel,'wait',a.prp_wait,'tail',modes['TAIL'],'effective_tpi',tpi,flush=True)
    print('T30 overlap',modes['OVERLAP'],'compact',modes['BUCKET'],flush=True)
    if a.prepare:
        if free and not a.run:print('Geometry only. Use --run with the T30 build to verify the binary manifest.')
        elif shift+h==3328 and not a.run:print('Geometry only. Optional CPU host required for 3328.')
        return
    need(exe and a.out,'use --run and --out')
    root=a.out.resolve();root.mkdir(parents=True,exist_ok=True)
    env=dict(os.environ)

    campaigns=0
    while H<1<<h and (not a.campaigns or campaigns<a.campaigns):
        if (root/'STOP').exists():break
        prefix=format(H,'0%dx'%((h+3)//4))
        path=root/(a.profile+('-zone36-' if a.span31 else '-zone-' if a.zone else '-')+prefix)
        if path.exists() and (path/'done.json').exists():
            if high:
                cfg=path/'input.json'
                need(cfg.stat().st_size<65536,'campaign metadata')
                old=json.loads(cfg.read_bytes())
                need(old.get('T30')==modes,'different stream or bucket settings, use a fresh --out')
                opts=dict(zip(old['args'][1::2],old['args'][2::2]))
                for k,v in (('head',h),('shift',shift),('prefix',prefix),('rows',a.rows),('plans',a.plans),
                            ('active',a.active),('select',a.select),('rescue',a.rescue),('wave',a.wave),
                            ('report',a.report),('target',a.target),('batch',a.batch),('fast',int(not a.strict)),
                            ('depth',a.depth),('dense',a.dense),('native-small',int(a.native_small)),('pipeline',int(a.pipeline)),
                            ('focus',a.focus),('async-checks',int(a.async_checks)),('check-depth',a.check_depth),('check-threads',a.check_threads),('lead',a.lead),('priority',a.priority),('drain',a.drain),('flights',a.flights),('burst',a.burst),('fill',a.fill),('prp-tpi',a.prp_tpi),('prp-grid',a.prp_grid),('kernel',a.kernel),('prp-wait',a.prp_wait),('audit',int(a.audit)),('workers',a.workers)):
                    need(opts.get('--'+k)==str(v),'different campaign settings, use a fresh --out')
                need(old['crt_sha256']==sha(crt),'different CRT')
                need(opts.get('--growth','1.15')==str(a.growth) and opts.get('--prefilter','1')==str(a.prefilter),
                     'different scoring or wave settings, use a fresh --out')
            H+=1;continue
        need(not path.exists(),'incomplete or occupied campaign '+str(path)+' (use a new folder for explicit repeat)')
        g=check_geometry(crt,shift,h,H,a.rows,a.plans);path.mkdir()
        outputs=path/'records.jsonl'
        records=Records(outputs,g,catalog,a.plans*a.rows)
        args=[exe,'--head',h,'--shift',shift,'--prefix',prefix,'--crt',crt,'--output',outputs,'--plans',a.plans,
              '--rows',a.rows,'--active',a.active,'--select',a.select,'--rescue',a.rescue,'--fast',int(not a.strict),
              '--depth',min(a.depth,1000000000),'--deep10',int(deep),'--alt',int(alt),'--workers',a.workers,
              '--report',a.report,'--batch',a.batch,'--target',a.target,'--wave',a.wave,'--audit',int(a.audit),
              '--pipeline',int(a.pipeline),'--native-small',int(a.native_small),'--dense',a.dense,
              '--prp-tpi',a.prp_tpi,'--prp-grid',a.prp_grid,'--focus',a.focus,'--async-checks',int(a.async_checks),'--check-depth',a.check_depth,'--check-threads',a.check_threads,'--lead',a.lead,'--priority',a.priority,'--drain',a.drain,'--flights',a.flights,'--burst',a.burst,'--fill',a.fill,'--kernel',a.kernel,'--prp-wait',a.prp_wait]
        if a.growth!=1.15 or a.prefilter!=1:
            args.extend(['--growth',a.growth,'--prefilter',a.prefilter])
        print('BEGIN',path,'H',H,'next',H+1,flush=True)
        meta={'T30':modes,'args':list(map(str,args)),'tpi':tpi,'grid':grid,'storage':pitch,'crt_sha256':sha(crt)}
        (path/'input.json').write_text(json.dumps(meta,indent=2),encoding='ascii')
        start=time.monotonic();total=None;reader_error=None
        with observe25(path), (path/'counters.txt').open('x',encoding='utf8') as log:
            with sp.Popen(meta['args'],cwd=root,env=env,stdout=sp.PIPE,stderr=sp.STDOUT,text=True,errors='replace') as proc:
                for line in proc.stdout:
                    print(line,end='',flush=True);log.write(line);log.flush()
                    if reader_error is None and line.startswith(('[x18-progress]','[x18-total]')):
                        try:records.take()
                        except (OSError,ValueError,KeyError,TypeError) as error:
                            reader_error=error
                            (root/'STOP').touch()
                    if line.startswith('[x18-total]'):total=dict(x.split('=',1) for x in line.split()[1:])
            code=proc.returncode
        if reader_error:raise reader_error
        n=records.take(final=code==0 or bool(code==130 and total and total.get('stop_seen')=='1'))
        if a.async_checks and total and (code==0 or code==130 and a.drain):
            need(total.get('async_checks')=='1' and int(total['check_depth'])==a.check_depth and
                 int(total['deferred30'])==int(total['queued'])==int(total['checked'])==int(total['check_drops'])+n and
                 int(total['check_after'])<=int(total['check_before']) and float(total['check_stall_ms'])==0,'async confirmation accounting')
        if code==130 and (root/'STOP').exists() and total and total.get('cancelled')=='1':
            if a.drain:
                need(total.get('stop_seen')=='1' and total.get('hard_stop')=='0','STOP interrupted before the drain completed')
                need(int(total['stop_kept'])==int(total['stop_closed']) and
                     int(total['inserted'])==int(total['retired'])+int(total['stop_skipped']) and
                     (a.drain!=2 or int(total['stop_skipped'])==0) and
                     int(total['queued'])==int(total['checked']) and int(total['reported'])==n,'STOP accounting')
                total.update(seconds=time.monotonic()-start,H=H)
                (path/'stopped.tmp').write_text(json.dumps(total,indent=2),encoding='ascii')
                (path/'stopped.tmp').rename(path/'stopped.json')
                print('STOP drained',total['stop_closed'],'rows, skipped',total['stop_skipped'],'young,',n,'records.')
            else:print('STOP immediate',n,'records.')
            print('Incomplete H',H,'repeat explicitly in a new directory.');break
        need(code==0 and total and total.get('cancelled')=='0','host exit '+str(code))
        need(n==int(total['reported'])==int(total['rescued_report'])+int(total['empty_report']) and int(total['queued'])==int(total['checked']) and
             int(total['raw'])==a.rows*a.plans and int(total['admitted'])==int(total['retired']),'campaign accounting')
        need(int(total['overlap'])==modes['OVERLAP'] and int(total['compact'])==modes['BUCKET'],'T30 mode mismatch')
        if modes['OVERLAP']:
            need(int(total['marked'])==int(total['ranked'])==a.plans and int(total['ready'])==0,'T30 queue accounting')
        need(int(total['kernel'])==a.kernel and int(total['prp_wait'])==a.prp_wait and int(total['tail26'])==modes['TAIL'],'T30 mode mismatch')
        need(all(int(total[x])==getattr(a,x) for x in ('flights','burst','fill','priority','drain','lead','focus')),'T30 scheduling mismatch')
        if a.focus:
            need(int(total['working_peak'])<=a.active and int(total['fresh_tests'])+int(total['carried_tests'])==int(total['tests']) and
                 int(total['focus_tests'])<=int(total['carried_tests']) and int(total['focus_rows'])<=int(total['retired']),'focus accounting')
        if a.kernel==4:
            need(0<=int(total['k4_tests'])<=int(total['tests']) and int(total['k4_grids'])*8192<=int(total['k4_tests']),'k4 accounting')
            if not int(total['k4_grids']):print('Small batches only. All candidates used TPI 4 fallback.')
        need(0<=int(total['burst_waste27'])<=int(total['burst_extra27'])<=int(total['tests']),'T30 burst accounting')
        if a.pipeline:need(int(total['tests'])==int(total['ladder_tests'])+int(total['closure_tests']),'T30 phases')
        if a.active:
            need(sum(int(total[f'bin{i}_calls']) for i in range(4))==int(total['calls']) and
                 sum(int(total[f'bin{i}_tests']) for i in range(4))==int(total['tests']),'T30 size histogram')
            if a.audit and int(total['calls']):need(int(total['spot_n'])>0,'missing T30 real batch audit')
        total.update(seconds=time.monotonic()-start,H=H)
        (path/'done.tmp').write_text(json.dumps(total,indent=2),encoding='ascii')
        (path/'done.tmp').rename(path/'done.json')
        campaigns+=1;H+=1
    print('FINISHED',campaigns,'next high limb',H,'end exclusive',1<<h)
if __name__=='__main__':
    try:main()
    except (OSError,ValueError) as err:raise SystemExit(str(err))

