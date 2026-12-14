"""Post-test diagnostic partial curves and unconfirmed MuSCAT2 target column.
This script is never part of the confirmatory decision. Raw inputs were covered by
the second seal and checked against the original acquisition hashes.
"""
from tt_ground_visibility import *
OUT=G/'explore'
def muscat(r,blob,variant):
    text=blob.decode(errors='replace').splitlines();keys=text[0].split();assert keys[:3]==['BJD_TDB','flux_star_0','flux_star_1']
    counts=sum(k.startswith('flux_star_')for k in keys)
    data=np.array([[num(x)for x in q.split()][:counts+1]for q in text[1:]if len(q.split())>=counts+1])
    t=data[:,0];a=data[:,1];c=data[:,2:];med=np.nanmedian(c,axis=0)
    keep=np.all(np.isfinite(c)&(c>0.),axis=0)
    if sum(keep)<4:raise ValueError('few stable references')
    cols=np.argsort(-med[keep]);b=c[:,keep][:,cols]
    ref=np.sum(b[:,:6],axis=1)if variant=='top6'else np.nanmedian(b/np.median(b,axis=0),axis=1)
    y=a/ref;ok=np.isfinite(y+t)&(y>0.)
    return t[ok],1.e6*(y[ok]/np.median(y[ok])-1.),dict(unambiguous=1,raw_table=0)
def candidates(variant):
    rows=verify(SECOND,COMMIT)
    receipts={f['fid']:f for f in read(RES/'receipts.csv')}
    chosen={q['fid']for q in read(RES/'geometry.csv')if q['unique']=='1'}
    blocks=[]
    for r in rows:
        if r['id']!='TT088':continue
        f=r['fid'];blob=gzip.decompress(blobpath(r).read_bytes());assert hashlib.sha256(blob).hexdigest()==receipts[f]['sha256']
        if r['site']=='muscat2':t,y,m=muscat(r,blob,variant)
        elif f in chosen:t,y,m=parse(r,blob)
        else:continue
        blocks.append(stage(r,t,y,m))
    return blocks
def grid(b,order,z):
    a=prepare_ground(b,order=order)
    D=a.project(make(a.x,z[:,None],b.w,b.h));u=-(D@a.r)/a.err**2;w=np.sum(D*D,axis=1)/a.err**2;v=1./(.25*b.d)**2
    value=.5*((u+v*b.d)**2/(v+w)-v*b.d**2-np.log1p(w/v));dep=(u+v*b.d)/(w+v)
    return value,dep
def explore(rows,variant,order):
    z=np.arange(-130.,152.,.5)
    likelihood=[];estimates=[];model=[]
    for n in sorted({b.n for b in rows}):
        blocks=[b for b in rows if b.n==n];a=blocks[0];k0=a.centers['sin0'][0]
        g=[grid(b,order,z)for b in blocks];prof=np.stack([q[0]for q in g])
        depth=np.stack([q[1]for q in g]);full=int(sum(v.diag['full']for v in blocks)>0)
        for use,sc in [('mean',prof.mean(axis=0)),('sum',prof.sum(axis=0))]:
            post=np.exp(sc-logsumexp(sc));lo,med,hi=np.interp([.158655,.5,.841345],np.cumsum(post)-.5*post,z)
            j=np.argmax(sc);base=a.diag['base']
            vals=dict(variant=variant,order=order,combination=use,cycle=n,filters=len(blocks),full=full,first_min=min(b.x[0]for b in blocks),last_min=max(b.x[-1]for b in blocks),base=base,conditional_mid_bjd=base+med/1440.,p16_min=lo,median_min=med,p84_min=hi,mode_min=z[j],max_score=sc[j],score0=np.interp(k0,z,sc),depth=np.mean(depth[:,j]),pred_sine=k0,line=a.centers['line'][0])
            estimates.append(vals)
            for k,(center,sigma)in a.centers.items():
                prior=-.5*((z-center)/sigma)**2
                model.append(dict(variant=variant,order=order,combination=use,cycle=n,key=k,score=logsumexp(sc+prior)-logsumexp(prior)))
            if variant=='top6' and order==1 and use=='mean':
                print('diagnostic',n,full,'times',*[round(v,2)for v in [lo,med,hi,z[j],k0]],'depth',int(vals['depth']),'mode',round(sc[j],2),flush=True)
        for b,(sc,dep)in zip(blocks,g):
            mode=z[np.argmax(sc)]
            likelihood.append(dict(variant=variant,order=order,n=n,band=b.band,fid=b.fid,mode=mode,max_score=np.max(sc),at_sine=np.interp(k0,z,sc),at_line=np.interp(a.centers['line'][0],z,sc),at_catalog=np.interp(0.,z,sc),depth=np.interp(k0,z,dep)))
    agg=[]
    for use in ['mean','sum']:
        dv={k:sum(q['score']for q in model if q['key']==k and q['combination']==use)for k in rows[0].centers}
        for k,v in dv.items():agg.append(dict(variant=variant,order=order,combination=use,key=k,total=v,vs_sine=v-dv['sin0'],vs_line=v-dv['line']))
        if use=='mean':print(variant,order,'relative to sine',[(k,round(dv[k]-dv['sin0'],2))for k in ['line','catalog','orbit03','orbit05','orbit07','orbit08','orbit11','orbit17']])
    return estimates,likelihood,model,agg
def run():
    OUT.mkdir(exist_ok=True)
    bundle=[[]for _ in range(4)]
    for v in ['top6','median']:
        blocks=candidates(v)
        for order in [1,2]:
            for arr,new in zip(bundle,explore(blocks,v,order)):arr.extend(new)
    for title,a in zip(['times','individual','models','combined'],bundle):write(OUT/(title+'.csv'),a)
if __name__=='__main__':run()
