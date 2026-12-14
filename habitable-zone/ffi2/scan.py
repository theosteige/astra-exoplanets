"""Paired event search with exposure integration and exactly symmetric signed trials."""
from pathlib import Path
import math,sys,time,io,gzip,json,ctypes as c
from itertools import product
from functools import lru_cache
from normalize import *
from geography import F,sha,read,utc,pd
from acquisition import SPLIT,jobs,paths,atomic,guard
from scipy.ndimage import maximum_filter1d
from scipy.optimize import minimize
lib=c.CDLL(str(Path('matched.so').resolve()))
P,I,D=c.c_void_p,c.c_int,c.c_double
lib.series.argtypes=[P,P,I,D,D,D,D,D,D,I,P];lib.series.restype=None
lib.recurrent.argtypes=[P,P,I,P,I,D,D,D,D,P];lib.recurrent.restype=I
lib.profile.argtypes=[P,I,P,P,I,P,P,I];lib.profile.restype=None
lib.phgrid.argtypes=[P,P,I,P,P,I,P,D,D,D,D,P];lib.phgrid.restype=None
S=288
def load(g,work,kind='combo',clean=True):
    r,steps=work[g];p,m=paths(g);meta=read(m)
    assert meta['split']==SPLIT and meta['source_id']==g and sha(p)==meta['npz_sha256']
    lookup={s:(c,h,k)for s,c,h,k in steps};curves=[]
    if meta['skip']:return r,meta,[]
    with np.load(p)as h:
        assert set(h.files)==set(meta['sectors'])
        for s in sorted(h.files,key=int):
            v=meta['sectors'][s]
            assert lookup[int(s)]==(v['cam'],v['ccd'],v['role'])
            q=build(g,h[s],int(s),v['cam'],v['ccd'],kind,clean)
            if q:curves.append(q)
    return r,meta,curves
def named_controls(variant='D',clean=True):
    from tars_controls import C,controls,parse
    src=pd.read_csv(F/'cohort.csv',nrows=6)
    known=controls()
    for r in src.itertuples():
        g=r.source_id;star=known[g];curves=[];meta=read(F/f'train/{g}.json')
        with np.load(F/f'train/{g}.npz')as h:
            for j,k in enumerate(sorted(h.files,key=int)):
                s=int(k);a=meta['sectors'][k]['header'];cam=a['CAMERA'];ccd=a['CCD'];assert s<=55
                if variant=='T'or(variant=='mix'and j>=max(1,len(h.files)//2)):
                    b=gzip.decompress((C/f'{g}_{s}.fits.gz').read_bytes())
                    u,info=parse(b,g,s,cam,ccd,star['tic'])
                else:u=h[k]
                q=build(g,u,s,cam,ccd,clean=clean)
                if q:curves.append(q)
        yield r,star,curves
def profiles(curves,dur,bins=S,amp=.84):
    start=int(np.floor(min(u.time[0]for u in curves)*bins));end=int(np.ceil(max(u.time[-1]for u in curves)*bins))
    levels=np.zeros((end-start+1,2),dtype='f4');parts=[];scatters=[]
    for u in curves:
        a=round(u.time[0]*bins)-start;b=round(u.time[-1]*bins)+1-start
        arr=levels[a:b]
        assert u.time.flags['C_CONTIGUOUS']and u.y.flags['C_CONTIGUOUS']and u.time.dtype==u.y.dtype==np.float64
        lib.series(u.time.ctypes.data,u.y.ctypes.data,len(u.time),u.dt,u.sig,dur/24.,.115,(a+start)/bins,1./bins,len(arr),arr.ctypes.data)
        ok=arr[:,1]>0
        if ok.sum()<120:arr.fill(0);continue
        noise=max(1.,float(mad(arr[ok,0])))
        arr/=noise
        # The measured control offsets motivate a conservative response prior for TARS.
        if u.product=='TARS':arr[:,1]*=amp
        scatters.append(noise);parts.append((a,b,u.sec))
    return levels,start,np.ascontiguousarray(parts,dtype='i4'),scatters
def crests(y,parts,dur,sgn,bins=S,cap=60,min_z=1.84):
    ix=[];m=2*max(3,round(.87*dur*bins/24))+1
    for a,b,sec in parts:
        z=y[a:b,0]*sgn
        best=np.flatnonzero((z>min_z)&(z>=maximum_filter1d(z,m)))
        if not len(best):continue
        order=best[np.argsort(-z[best],kind='stable')[:max(13,int(1.35*cap/len(parts)))]]
        ix.extend((z[v],int(a+v))for v in order)
    take=sorted(ix,key=lambda x:(-x[0],x[1]))[:cap]
    return np.asarray(sorted(x[1]for x in take),dtype='i4')
def scored(r,curves,mode='main',cap_extra=0):
    if len(curves)<2:return []
    tau=.0756*24*r.rad/r.mass**(1/3)
    p0,p1=max(.90*r.p_venus,2.7),min(105.,1.09*r.p_mars)
    if mode=='control':p0=min(p0,6.);p1=max(p1,40.)
    dlim=(.0091577*2.5/r.rad)**2
    allpeaks=[];baseline=curves[-1].time[-1]-curves[0].time[0]
    # Retain short grazing candidates as well as near-central events.
    for dur in [.77,1.00,1.30,1.69,2.20,2.86,3.72,4.83,6.28]:
        lo=max(p0,(dur/(tau*1.23))**3);hi=min(p1,(dur/(tau*.49))**3)
        if lo>=hi:continue
        arr,offset,parts,red=profiles(curves,dur)
        if len(parts)<2:continue
        cap=cap_extra+min(77,max(30,12*len(parts))) if lo>=9 else cap_extra+min(55,max(28,10*len(parts)))
        for sgn in [1,-1]:
            ix=crests(arr,parts,dur,sgn,cap=cap)
            if len(ix)<2:continue
            out=np.empty((len(ix)*(len(ix)-1)//2,16),dtype='d')
            n=lib.recurrent(arr.ctypes.data,parts.ctypes.data,len(parts),ix.ctypes.data,len(ix),lo*S,hi*S,sgn,dlim,out.ctypes.data)
            assert 0<=n<=len(out)
            for j in np.argsort(-out[:n,6])[:12]:
                u,v,k,p,z,drop,rank,depth,chi,nev,above,nsec,high,worst,nsig,err=out[j]
                per=p/S;ep=(offset+u)/S;span=(v-u)/S
                rp=r.rad/.0091577*np.sqrt(depth);flux=r.lum/(r.mass*(per/365.25)**2)**(2./3)
                allpeaks.append(dict(sign=sgn,period=per,epoch=ep,duration=dur,z=z,rank=rank,drop=drop,depth=depth,err=err,chi=chi,n=int(nev),nsec=int(nsec),nsig=int(nsig),positive=int(above),high=high,worst=worst,span=span,cycles=int(k),rp=rp,flux=flux,red=float(np.median(red)),ns=int(len(ix)),ratio=dur/(tau*per**(1/3))))
    # Suppress duplicate clocks while retaining distinct alternate cycle counts.
    result=[]
    for sgn in [1,-1]:
        chosen=[];y=sorted((v for v in allpeaks if v['sign']==sgn),key=lambda a:-a['rank'])
        for v in y:
            if any(abs(u['period']-v['period'])*baseline/v['period']<.68*max(u['duration'],v['duration'])/24 and abs((u['epoch']-v['epoch']+.5*u['period'])%u['period']-.5*u['period'])<.80*max(u['duration'],v['duration'])/24 for u in chosen):continue
            chosen.append(v)
            if len(chosen)>=14:break
        result.extend(chosen)
    return result
def stats(curves):
    return dict(nvisit=len(curves),n_bank=sum(u.bank>0 for u in curves),n_clean=sum(u.corrected for u in curves),n_periodic=sum(u.periodic for u in curves),n_tars=sum(u.product=='TARS'for u in curves),npts=sum(len(u.time)for u in curves),days=sum(u.dt*len(u.time)for u in curves),hour_ppm=np.median([u.sig*np.sqrt(u.dt*24)*1.e6 for u in curves])if curves else None)
def summarize(peaks,sign):
    q=[p for p in peaks if p['sign']==sign]
    if not q:return '—'
    y=q[0];return ' '.join([str(round(y['period'],5)),str(round(y['rank'],2)),str(round(y['z'],2)),str(round(y['rp'],2)),str(y['n'])])
def run_controls():
    start=time.monotonic()
    for mode in ['D','mix','T']:
        for r,star,curves in named_controls(mode):
            peaks=scored(r,curves,'control')
            hits=[i+1 for i,p in enumerate(peaks)if p['sign']==1 and abs(p['period']/star['period']-1)<.0015]
            print('CONTROL',mode,star['name'],len(curves),'known',star['period'],'pos',summarize(peaks,1),'neg',summarize(peaks,-1),'match',hits[:2],round(time.monotonic()-start,2),flush=True)
def scan(lo,hi,tag='scores',cap=0):
    work=jobs();start=time.monotonic();dst=Path(tag);dst.mkdir(exist_ok=True)
    print('SCAN',utc(),'scope',lo,hi,'dst',dst,'source hashes',{p:sha(p)for p in ['matched.cpp','normalize.py','scan.py','cameras/summary.json']},flush=True)
    count=0
    for g in list(work)[int(lo)-1:int(hi)]:
        if not paths(g)[1].exists():continue
        out=dst/f'{g}.json.gz'
        if out.exists():continue
        r,meta,curves=load(g,work)
        metrics=stats(curves);metrics.update(tic=meta['ids'][0]if meta['ids']else 0,skip=meta['skip'],survey_id=r.survey_id,source_id=g)
        if not metrics['skip']and len(curves)<2:metrics['skip']='insufficient_usable'
        peaks=scored(r,curves,cap_extra=int(cap))
        atomic(out,gzip.compress((json.dumps(dict(metrics=metrics,peaks=peaks))+'\n').encode(),compresslevel=4,mtime=0))
        count+=1
        if count%25==0 or count<=3 or any(p['rank']>=6.35 for p in peaks):
            print('STAR',r.survey_id,g,metrics['tic'],len(curves),metrics['skip'],'pos',summarize(peaks,1),'neg',summarize(peaks,-1),'elapsed',round(time.monotonic()-start,2),flush=True)
    print('FINISHED',count,round(time.monotonic()-start,2),flush=True)
def saved(g,tag='scores'):
    return json.loads(gzip.decompress((Path(tag)/f'{g}.json.gz').read_bytes()))
if __name__=='__main__':
    if sys.argv[1]=='controls':run_controls()
    else:scan(*sys.argv[1:])
