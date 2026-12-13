"""Retrieve the separately clocked 20 s SPOC products. The photons overlap with the 2 min files."""
from hip_check_controls import *
from hip_other import P
def fetch(sec):
    p=P/f's{sec:04d}_fast.npz'
    if p.exists():return p
    manifest=P/f'tesscurl_sector_{sec}_fast-lc.sh.txt'
    rows=[x for x in manifest.read_text().splitlines() if f'-{HIP:016}-' in x]
    assert len(rows)==1
    filename=rows[0].split()[-1].split('/')[-1]
    assert filename.endswith('fast-lc.fits') and filename.startswith('tess')
    a,meta=readproduct((HIP,sec,filename))
    np.savez_compressed(p,**a)
    meta['extracted_sha256']=sha(p.read_bytes())
    save(p.with_suffix('.json'),json.dumps(meta,indent=1).encode())
    return p
def measure(sec):
    p=fetch(sec)
    with np.load(p) as z:h={k:z[k].astype(float) if k!='QUALITY' else z[k] for k in z.files}
    v=loadref();t=h['TIME'];T=v.epoch+round((MID[sec]-v.epoch)/v.period)*v.period
    q=h['QUALITY'];g=abs(t-T)<.13
    print(sec,'at dip',np.unique(q[g],return_counts=True),'PDC',np.isfinite(h['PDCSAP_FLUX'][g]).sum(),flush=True)
    r=[]
    for field in ['PDCSAP_FLUX','SAP_FLUX']:
        for policy in ['clean','scattered','all']:
            good=valid(q,sec,policy)&np.isfinite(t+h[field])&(h[field]>0)&(abs(t-T)<.62)&~others(t)
            if (good&g).sum()<70:continue
            x=t[good]-T;y=h[field][good]
            y=(y/np.median(y[abs(x)>.165])-1.)*1.e6
            m=abs(y)<max(12000.,6*mad(y))
            x=x[m];y=y[m]
            theta=-transit(x,v.period,v.k,v.b,v.durh/24.,exp=1/4320,n=1)/(v.k**2*1.e6)
            p1,p2=[h[k][good][m] for k in ['POS_CORR1','POS_CORR2']]
            if np.isfinite(p1+p2).sum()>80:
                p1,p2=[np.interp(x,x[np.isfinite(vv)],vv[np.isfinite(vv)]) for vv in (p1,p2)]
            else:p1=p2=x*0
            X=np.c_[np.ones_like(x),x]
            for tag,A in [('time',X),('quad',np.c_[X,x**2]),('pos',np.c_[X,p1,p2])]:
                d,s,e,n=compare(x,theta,y,A)
                r.append(dict(sec=sec,field=field,policy=policy,basis=tag,depth=d,err=e,nominal=s,z=d/e,n=len(x),inside=(abs(x)<.12).sum(),noise=n))
                if tag=='time':
                    base=project(y+d*theta,A)-d*theta
                    pd.DataFrame(dict(t=x+T,x=x,y=y,local=base,model=-d*theta)).to_csv(OUT/f'fast_{sec}_{field}_{policy}.csv',index=False)
    return r
if __name__=='__main__':
    cases=pd.DataFrame([v for s in (97,107,108) for v in measure(s)])
    cases.to_csv(OUT/'fast_tests.csv',index=False)
    print(cases[(cases.basis=='time')&(cases.policy!='scattered')].round(2).to_string(index=False))
