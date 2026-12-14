"""Concurrent MAST request worker restricted to D/T visits in the remote split."""
from geography import *
from pathlib import Path
from tars_controls import session,parse as parse_tars
from tars_probe import url as tars_url
from priority_mask import load_masks
from collections import Counter,defaultdict
from concurrent.futures import ThreadPoolExecutor,as_completed
from astropy.io import fits
import sys,gzip,io,time,shutil,subprocess,hashlib
ROOT=Path('discovery')
REMOTE='7bd923cdd151dcb9bf1f1f70a17e83255bc68070'
SPLIT='bb3b03f7244390dfc373d9186492a66cc1755c7e1f8523e369d52701e61bb10a'
def verify():
    assert sha('split.json')==SPLIT
    for f,h in read('split.json')['sha256'].items():assert sha(f)==h,f
    return pd.read_csv('roster.csv',dtype={'source_id':'int64','name_2mass':'string'})
def jobs():
    tab=verify();d=defaultdict(list);reserved=defaultdict(set)
    with gzip.open('roles.csv.gz','rt')as f:
        for r in csv.DictReader(f):
            g=int(r['source_id']);s=int(r['sec']);role=r['role_code']
            if role=='R':reserved[g].add(s);continue
            assert (role=='D'and 1<=s<=55)or(role=='T'and 56<=s<=96)
            d[g].append((s,int(r['cam']),int(r['ccd']),role))
    assert sum(len(k)for k in d.values())==30288 and len(d)==6785
    out={}
    for r in tab.itertuples(index=False):
        g=r.source_id;ls=d[g]
        assert len(ls)==r.dn and max(t[0]for t in ls)<min(reserved[g])
        assert not any(role=='T'for s,c,h,role in ls)or r.tars_ok
        out[g]=(r,tuple(ls))
    return out
def guard():
    free=shutil.disk_usage('.').free
    used=int(subprocess.check_output(['du','-sk','.']).split()[0])*1024
    if free<13.35*2**30 or used>2.68*2**30:raise RuntimeError(('disk limit',free,used))
    return round(used/2**20),round(free/2**30,2)
def atomic(p,b):
    tmp=p.with_suffix(p.suffix+'.pending')
    tmp.write_bytes(b);tmp.replace(p)
def hashed(x):return hashlib.sha256(x).hexdigest()
def parse_tglc(raw,g,s,c,h,r):
    assert raw.startswith(b'SIMPLE')and len(raw)%2880==0
    with fits.open(io.BytesIO(raw),memmap=False)as hd:
        ph=hd[0].header;th=hd[1].header
        assert int(ph['GAIADR3'])==g and int(ph['SECTOR'])==s and ph['CAMERA']==c and ph['CCD']==h
        assert th['BJDREFI']==2457000 and th['TIMESYS']=='TDB'
        sep=np.hypot((ph['RA_OBJ']-r.ra)*np.cos(np.radians(r.dec)),ph['DEC_OBJ']-r.dec)*3600
        assert sep<1., (g,sep)
        fields={k:ph.get(k)for k in ['TICID','TESSMAG','GAIADR3','RA_OBJ','DEC_OBJ']}
        fields.update({k:th.get(k)for k in ['XPTIME','NEAREDGE','CPSF_ERR','CAPE_ERR','TSTART','TSTOP']})
        a=hd[1].data
        ar=np.rec.fromarrays([a['time'].astype('f8'),a['cal_aper_flux'].astype('f4'),a['cal_psf_flux'].astype('f4'),(a['TESS_flags']!=0).astype('u1')+2*(a['TGLC_flags']!=0).astype('u1')],names='t,a,p,f')
    return ar,fields
def urls(g,s,c,h,tic,role):
    if role=='D':
        assert 1<=s<=55
        stem=str(g)[:14].zfill(16);sub='/'.join(stem[i:i+4]for i in range(0,16,4))
        tail=f'/tglc/s{s:04d}/cam{c}-ccd{h}/{sub}/hlsp_tglc_tess_ffi_gaiaid-{g}-s{s:04d}-cam{c}-ccd{h}_tess_v1_llc.fits'
        return ('https://stpubdata.s3.amazonaws.com/mast/hlsp'+tail,'https://archive.stsci.edu/hlsps'+tail)
    assert role=='T'and 56<=s<=96 and tic>0
    return (tars_url(tic,s,c,h),)
def paths(g):return ROOT/f'{g}.npz',ROOT/f'{g}.json'
def work(g,prepared,masks):
    p,meta=paths(g);r,planned=prepared[g]
    if meta.exists():
        h=read(meta);assert sha(p)==h['npz_sha256'] and h['split']==SPLIT;return h,0
    assert not p.exists()and not any(Path('forecasts').glob(f'{g}*'))
    summary=dict(survey_id=r.survey_id,source_id=g,remote_commit=REMOTE,split=SPLIT,mask=sha('metadata/prior_mask.json'),started=utc(),sectors={},issues=[],skip='')
    bytes_tr=0;products={};ids=set()
    if g in masks['stars']:summary['skip']='prior_gaia_or_2mass'
    for s,c,h,role in planned:
        if summary['skip']:break
        if role=='T'and not ids:
            summary['issues'].append(dict(sec=s,issue='no TIC resolved for TARS'));continue
        tic=next(iter(ids))if ids else 0
        for u in urls(g,s,c,h,tic,role):
            stamp=utc()
            try:
                z=session().get(u,timeout=(10,32));z.raise_for_status()
                raw=z.content;bytes_tr+=len(raw)
                if role=='D':ar,fields=parse_tglc(raw,g,s,c,h,r)
                else:
                    assert r.tars_ok and r.coordinated>1050 and r.ours>1050
                    ar,fields=parse_tars(raw,g,s,c,h,tic,r.ra,r.dec)
                x=str(fields.get('TICID')).strip()
                if x.isdigit()and int(x)>0:ids.add(int(x))
                products[str(s)]=ar
                summary['sectors'][str(s)]=dict(url=u,cam=c,ccd=h,role=role,header=fields,n=len(ar),sha256=hashed(raw),size=len(raw),requested=stamp,received=utc())
                if ids&masks['two']:summary['skip']='two_minute'
                elif ids&masks['known']:summary['skip']='prior_TIC'
                elif len(ids)>1:summary['skip']='ambiguous_TIC'
                break
            except Exception as e:summary['issues'].append(dict(sec=s,url=u,requested=stamp,issue=repr(e)[:230]))
    if not ids and not summary['skip']:summary['skip']='no_TIC'
    if len(products)<2 and not summary['skip']:summary['skip']='under_two_visits'
    o=io.BytesIO();np.savez_compressed(o,**products);b=o.getvalue()
    summary.update(ids=sorted(ids),planned=len(planned),received=len(products),npz_sha256=hashed(b),complete=utc())
    atomic(p,b);atomic(meta,(json.dumps(summary,indent=1)+'\n').encode())
    return summary,bytes_tr
def run(lo=1,hi=6785,workers=3):
    if not __debug__:raise RuntimeError('Use Python with assertions enabled')
    q=jobs();m=load_masks();ROOT.mkdir(exist_ok=True)
    assert 1<=lo<=hi<=len(q)and 1<=workers<=3
    start=time.monotonic();t=Counter();skips=Counter();bad=Counter()
    print('DISCOVERY ONLY',utc(),REMOTE,SPLIT,'range',lo,hi,'workers',workers,'guard',guard(),flush=True)
    with ThreadPoolExecutor(max_workers=workers)as ex:
        order=list(q)[lo-1:hi]
        for a in range(0,len(order),64):
            used,free=guard()
            js=[ex.submit(work,g,q,m)for g in order[a:a+64]]
            for job in as_completed(js):
                h,n=job.result();t['stars']+=1;t['files']+=h['received'];t['requests']+=h['planned'];t['bytes']+=n;t['T']+=sum(s['role']=='T'for s in h['sectors'].values())
                if h['skip']:skips[h['skip']]+=1
                for q0 in h['issues']:bad[q0['issue'].split('(')[0]]+=1
                if t['stars']%25==0 or t['stars']in [1,5,12,len(order)]:
                    print('through',lo+t['stars']-1,'good',t['files'],'TARS',t['T'],'missing/skipped',t['requests']-t['files'],'MB',round(t['bytes']/1e6,1),'MiB on disk',used,'free GiB',free,'elapsed',round(time.monotonic()-start,1),'excluded',dict(skips),'exceptions',dict(bad),flush=True)
    print('END',utc(),dict(t),dict(skips),dict(bad),guard(),flush=True)
if __name__=='__main__':run(*map(int,sys.argv[1:]))
