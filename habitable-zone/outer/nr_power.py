"""Timing-only information estimates, conservative per-night error scenarios and published clocks."""
from nr_split import *
def support(t,instr,jitter,prot,periods):
    base=[np.ones(len(t)),t-t.mean()]
    if len(set(instr))>1:base.append(np.array(instr)=='H')
    if prot:
        phase=2.*np.pi*(t-t.mean())/prot;base.extend([np.cos(phase),np.sin(phase)])
    x=np.column_stack(base)/jitter[:,None];w=2.*np.pi*(t-t.mean())[:,None]/periods
    h=np.stack((np.cos(w),np.sin(w)),axis=-1).reshape((len(t),-1))/jitter[:,None]
    h-=x@np.linalg.lstsq(x,h,rcond=None)[0]
    h=h.reshape((len(t),len(periods),2));g=np.einsum('npa,npb->pab',h,h)
    s=np.sqrt(np.clip(np.linalg.eigvalsh(g),0.,None));return np.linalg.norm(s,axis=1)/np.sqrt(2.),s[:,0]
def run():
    if (N/'allocation.json').exists():raise FileExistsError
    rows=read(N/'allocation.csv.gz');out=[]
    for ix,x in enumerate(selected()):
        name=x['target_name'];p0=num(x['pin']);p1=num(x['pout'])
        P=np.geomspace(p0,p1,121)if ix<3 else np.array([9.0105414 if ix==3 else 1.2392495])
        mass=num(x['mass']);amp=K(3.,P,mass)if ix<3 else np.array([K(6.75,P[0],mass)if ix==3 else 9.2])
        rotation=[1.8,1.96,None,None,None][ix]
        eN=[5.,5.,12.,9.,11.][ix];eH=[8.,8.,100.,60.,40.][ix]
        for role in ['D','R']:
            z=defaultdict(list)
            for v in rows:
                if v['arm']==role and v['star']==name:z[(v['instrument'][0],int(v['night']))].append(num(v['bjd']))
            for kind in ['both','nir']:
                pairs=sorted([k for k in z if kind=='both'or k[0]=='N'])
                inst=[v[0]for v in pairs];t=np.array([np.mean(z[v])for v in pairs])
                jitter=np.array([eH if k=='H'else eN for k in inst])
                a,b=support(t,inst,jitter,rotation,P)
                out.append(dict(star=name,role=role,kind=kind,points=len(t),sigmaN=eN,sigmaH=eH,K=np.median(amp),
                    zref=np.median(amp*a),lowphase=np.median(amp*b),z10=np.median(amp*a)*10./3. if ix<3 else''))
    write(N/'power.csv',out)
    print([(z['star'],z['role'],round(z['zref'],2),round(num(z['z10']),2))for z in out if z['kind']=='both'])
if __name__=='__main__':run()
