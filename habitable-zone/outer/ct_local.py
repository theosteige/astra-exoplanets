"""Exploratory ephemeris repairs. Evaluate equal period, epoch and width grids at both signs."""
from ct_fit import *
from gi_wide import clean,project_grid,MIN
import time
CTLOCK='e994faa4de485890e03b8403dc5c5c6b633a1d3dad08dc52b27fda50e55f64a6'
def groups():
    ret=defaultdict(list)
    for q in access(CTLOCK):ret[q['tic']].append(q)
    return ret
def curves(rows):
    return [(int(q['sector']),*read_arrays(q),float(q['crowd']))for q in rows]
def evaluate(r,parts):
    p,t0,h=[float(r[k])for k in ['period','epoch_bjd','hours']];t0-=2457000.
    sig=num(r['period_error']);sig=sig if sig>0. else .002*p
    eps=num(r['epoch_error']);eps=eps if eps>0. else .025
    span=max(abs(x-t0)for b in parts for x in (b.t[0],b.t[-1]))
    w=h*60.
    step=float(np.clip(w*.12,4.,20.))/MIN
    pextent=min(.05*p,max(3.*sig,step*p/max(p,span)*3.))
    tlim=min(.23*p,max(2.8*eps,.65*w/MIN))
    npair=min(6000,max(4,math.ceil(pextent*max(1.,span/p)/step)));nt=max(3,min(30,math.ceil(tlim/step)))
    per=np.linspace(p-pextent,p+pextent,2*npair+1);epoch=t0+np.linspace(-tlim,tlim,2*nt+1)
    output=[]
    for width in [.69*w,.91*w,1.08*w]:
        scores=np.zeros((4,len(per),len(epoch)),dtype='f8');counts=np.zeros(scores.shape[1:],dtype='i2')
        for b in parts:
            dt=step/2.;axis=np.arange(b.t[0],b.t[-1]+dt,dt)
            mat,scale=project_grid(b,axis,width);a,wgt=mat.T
            u,v=b.t[0]-epoch[-1],b.t[-1]-epoch[0]
            nlo=math.ceil(min(u/per[0],u/per[-1]));nhi=math.floor(max(v/per[0],v/per[-1]))
            for n in range(nlo,nhi+1):
                rng=np.flatnonzero((n*per>u-dt)&(n*per<v+dt))
                if not len(rng):continue
                cut=slice(rng[0],rng[-1]+1)
                pick=np.rint((n*per[cut,None]+epoch[None,:]-axis[0])/dt).astype('i4')
                keep=(pick>=0)&(pick<len(axis));np.clip(pick,0,len(axis)-1,out=pick)
                U=a[pick]*keep;V=wgt[pick]*keep
                scores[0,cut]+=U;scores[1,cut]+=V
                np.maximum(scores[2,cut],U,out=scores[2,cut]);np.maximum(scores[3,cut],-U,out=scores[3,cut])
                counts[cut]+=V>0
        for sign in [1,-1]:
            u=sign*scores[0];den=scores[1]
            high=scores[2]if sign==1 else scores[3]
            use=(counts>=3)&(den>0.)&(high<.68*u)
            val=np.where(use,u/np.sqrt(np.maximum(den,1.e-28)),0.)
            i,j=np.unravel_index(np.argmax(val),val.shape)
            output.append(dict(id=r['id'],tic=r['tic'],name=r['name'],status=r['status'],sign=sign,width=width,pgrid=len(per),egrid=len(epoch),trials=len(per)*len(epoch),eligible=int(np.sum(use)),p_margin=pextent,epoch_margin=tlim,period=per[i],epoch_bjd=epoch[j]+2457000.,z=val[i,j],n=int(counts[i,j]),depth=u[i,j]/max(den[i,j],1.e-28),largest=high[i,j]/max(u[i,j],1.e-28)if val[i,j]>0 else ''))
    return output
def run():
    g=groups();cat=defaultdict(list);bank=[];fits=[];events0=[]
    for q in read(T/'local.csv'):cat[q['tic']].append(q)
    for t,rows in cat.items():
        seq=curves(g[t]);a=[z for x in seq if (z:=clean(*x))is not None]
        for q in rows:
            stats=evaluate(q,a);bank.extend(stats)
            both=[]
            for sign in [1,-1]:
                top=max((r for r in stats if r['sign']==sign),key=lambda r:r['z'])
                evt=[];model=None;ez=0.;depth=0.;bri=0.;sig=0.
                if top['z']>=4.:
                    q1=dict(q,period=top['period'],epoch_bjd=top['epoch_bjd'])
                    gg,ev=events(q1,seq,[q1])
                    if sign==-1:
                        for x in ev:x.mat[::2]*=-1
                    model=template(gg,ev)if len(ev)>=3 else None
                    if model is not None:
                        ez,depth,bri=model.z,model.depth,model.reverse
                        sig=int(ez>=7. and ez>=1.20*bri and top['z']>=6.5 and .15*float(q['depth_ppm'])<depth<3.*float(q['depth_ppm']))
                        if sig:
                            evt=eventrows(q1,gg,ev,model)
                            for r in evt:r.update(sign=sign)
                f=dict(**top,refined_z=ez,refined_depth=depth,refined_reverse=bri,accepted=sig,strict=sum(r['strict']for r in evt))
                fits.append(f);both.append(f);events0.extend(evt)
            print(q['id'],q['name'],[(z['sign'],round(z['z'],2),round(z['period'],5),z['accepted'],z['strict'])for z in both],flush=True)
    out=T/'recentered';out.mkdir(exist_ok=True);write(out/'grid.csv',bank);write(out/'signed.csv',fits);write(out/'signed_events.csv.gz',events0)
    pos=[r for r in fits if r['sign']==1];keep=[r for r in events0 if r['sign']==1]
    for q in pos:q.update(primary=1)
    write(out/'fits.csv',pos);write(out/'events.csv.gz',keep);tt_scan.V=out;tt_scan.run()
    stat=[]
    for q in pos:
        v=diagnostic(q,[e for e in keep if e['id']==q['id']and e['strict']])
        if v:stat.append(v)
    if stat:write(out/'sparse.csv',sorted(stat,key=lambda x:x['p']))
    print('total',sum(v['trials']for v in bank if v['sign']==1),'per sign',flush=True)
if __name__=='__main__':run()
