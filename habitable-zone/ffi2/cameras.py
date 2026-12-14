"""Out-of-sample TGLC detector controls from earlier FFI training stars only."""
from geography import *
from normalize import base,mad
from priority_mask import load_masks
from collections import defaultdict,Counter
import warnings,time
def one(K,entries):
    sec,cam=K
    if len(entries)<10:return
    light=[]
    # Prefer brighter stars and interleave detectors.
    seen=Counter();choices=[]
    for mag,g,ccd in sorted(entries):
        seen[ccd]+=1;choices.append([mag+.08*seen[ccd],g,ccd])
    for _,g,ccd in sorted(choices):
        with np.load(F/f'train/{g}.npz')as h:u=h[str(sec)]
        out=base(sec,u,cam,ccd)
        if not out:continue
        c,ok=out
        if ok.mean()<.45 or mad(c.y)>1.86*c.sig:continue
        z=np.full(len(u),np.nan)
        z[ok]=np.clip(c.y/c.sig,-5.,5.)
        light.append((g,ccd,u['t'],z))
        if len(light)>=60:break
    if len(light)<10:return
    n=Counter(len(u[2])for u in light).most_common(1)[0][0]
    v=[u for u in light if len(u[2])==n]
    if len(v)<10:return
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',RuntimeWarning)
        t=np.nanmedian(np.stack([u[2]for u in v]),axis=0)
        raw=np.column_stack([u[3]for u in v])
        valid=np.isfinite(raw).sum(axis=1)>=max(7,len(v)*.55)
        if valid.sum()<200:return
        med=np.nan_to_num(np.nanmedian(raw,axis=1));med[~valid]=0.
    raw=np.nan_to_num(raw)
    x=raw-np.outer(med,med@raw/max(1.e-8,med@med));x[~valid]=0
    val,vec=np.linalg.eigh(x.T@x)
    top=np.flatnonzero(val>1.4*np.median(val))[-4:]
    X=np.column_stack([med,x@vec[:,top]])
    X/=np.maximum(np.std(X[valid],axis=0),1.e-12)
    path=Path('cameras')/f'{sec}_{cam}.npz'
    np.savez_compressed(path,t=t,ok=valid,X=X.astype('f4'),ids=np.array([u[0]for u in v],dtype='i8'),ccd=np.array([u[1]for u in v],dtype='u1'),raw=np.rint(raw*20).astype('i1'))
    return len(v),len(top),sha(path)
def run():
    begin=time.monotonic()
    groups=defaultdict(list);prior=load_masks()
    ids=set(pd.read_csv('roster.csv').source_id)
    for p in sorted((F/'train').glob('*.json')):
        m=read(p);g=m['source_id'];assert g not in ids
        s=read(F/f'scores/{g}.combo.json')['stats']
        if s['skip']or s['name']or s['tic']in prior['known']or s['tic']in prior['two']or g in prior['stars']:continue
        for sec,q in m['sectors'].items():
            assert 1<=int(sec)<=55
            h=q['header'];mag=h['TESSMAG']
            if mag and 10<mag<16.3:groups[int(sec),h['CAMERA']].append((mag,g,h['CCD']))
    info={}
    Path('cameras').mkdir(exist_ok=True)
    for k in sorted(groups):
        got=one(k,groups[k])
        if got:info[str(k)]=got
        if k[1]==4:print(k[0],len(info),round(time.monotonic()-begin,2),flush=True)
    Path('cameras/summary.json').write_text(json.dumps(info,indent=1)+'\n')
    print('Done',len(groups),len(info),sum(v[0]for v in info.values()),round(time.monotonic()-begin,2))
if __name__=='__main__':run()
