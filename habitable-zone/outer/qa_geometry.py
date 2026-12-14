"""Component, exposure and calendar geometry for a proposed historical Gl 725 A joint search."""
from qa_power import *
PIN=20.60257414089898;POUT=82.07512467482731;MS=.339
B=11.2201;OLDPEAK=53.66029144147961
def optical():
    T,D,pe,jv_dr,so,guards=calendar();opt=read(CAL/'optical.csv')
    ar=read('joint725/objects.csv')
    if [v['name']for v in ar if v['same']=='1'and v['target']=='Gl725A']!=['HD 173739']:raise ValueError('A mismatch')
    receipt=json.loads((CAL/'optical.json').read_bytes())
    if dig(Path('qa_round.py'))!=receipt['adapter']or receipt['seal']!=AUTH or receipt['digest']!=dig(CAL/'optical.csv'):raise ValueError('DR1')
    anti=[]
    for v in opt:
        b=num(v['bjd']);match=v['object']==N
        veto=min(np.min(abs(T-b)),np.min(abs(pe-b)))<=1.01
        same=min(abs(jv_dr-b))<=1.01
        use=match and not veto and not same
        anti.append(dict(**v,sameJVD=int(same),reserve=int(veto),use=int(use),Tgap=min(abs(T-b)),CARMENESgap=min(abs(pe-b)),JVgap=min(abs(jv_dr-b))))
    if any(t['reserve']for t in anti):raise ValueError('reserved component')
    return so,anti
def infrared(positions):
    _,_,_,_,_,guards=calendar();result=[]
    for r in positions:
        # No geometric inference from a label alone. Keep strict single-epoch association and reject equivocal pointings.
        vetoes={k:int(r['night']in v)for k,v in guards.items()}
        true=r['star']=='Gl725A'
        matched=(r['same']<=4. and r['other']-r['same']>=5.)
        ok=true and matched and not any(vetoes.values())
        result.append(dict(**r,**vetoes,matched=int(matched),use=int(ok)))
    return result
def sets(so,dr,ir):
    D={};R={}
    t=np.array([u['bjd']for u in so if u['role']=='D'])
    r=np.array([u['bjd']for u in so if u['role']=='possible_test'])
    if len(t)!=84 or len(r)!=59 or min(abs(t[:,None]-r).min(axis=1))<=1.01:raise ValueError('internal split')
    D['SO']=t;R['R']=r
    for key,values in [('DR1',[(math.floor(num(u['bjd'])),num(u['bjd']))for u in dr if u['use']]),('IR',[(u['night'],u['BJD'])for u in ir if u['use']])]:
        if not values:continue
        d=defaultdict(list)
        for label,b in values:d[label].append(b)
        x=np.array([np.mean(d[k])for k in sorted(d)])
        if np.min(abs(r[:,None]-x))<=1.01:raise ValueError('test overlap')
        if len(x)>=24:D[key]=x
    return {**D,**R}
def strength(period):return .08946*(365.25/period)**(1./3.)*MS**(-2./3.)
def projections(t,p,theta,stress):
    x=t-t.mean()
    Z=[np.ones(len(t)),x/np.ptp(x)]
    for base in [B]+([103.1,51.55,37.9]if stress else []):
        phase=x*(2*np.pi/base);Z.extend([np.sin(phase),np.cos(phase)])
    Z=np.asarray(Z).T
    h=(t[:,None]-2459000.)*(2*np.pi/p[None,:])
    V=np.stack([np.sin(h),np.cos(h)],axis=2).reshape(len(t),-1)
    W=(V-Z@np.linalg.lstsq(Z,V,rcond=1.e-10)[0]).reshape(len(t),len(p),2)
    return np.sum((W[:,:,0,None]*np.cos(theta)+W[:,:,1,None]*np.sin(theta))**2,axis=0)
def power(t):
    p=np.geomspace(PIN,POUT,240);theta=(np.arange(64)+.5)*np.pi/64.
    noise={'best':dict(DR1=2.,SO=2.,IR=3.,R=2.),'standard':dict(DR1=2.5,SO=2.5,IR=4.,R=2.5),'poor':dict(DR1=3.5,SO=3.5,IR=7.,R=3.5)}
    rows=[]
    for stress in [0,1]:
        x={k:projections(v,p,theta,stress)for k,v in t.items()}
        for m in [1.,3.,5.,10.]:
            for n,errors in noise.items():
                v={k:np.sqrt(u)*m*strength(p)[:,None]/errors[k]for k,u in x.items()}
                a=np.sqrt(sum(q*q for k,q in v.items()if k!='R'));r=v['R']
                rows.append(dict(rotation=stress,mass=m,noise=n,DR1=np.median(v['DR1']),SO=np.median(v['SO']),IR=np.median(v['IR'])if 'IR'in v else '',D=np.median(a),R=np.median(r),D10=np.quantile(a,.1),R10=np.quantile(r,.1),pass64=np.mean((a>=6)&(r>=4)),pass65=np.mean((a>=6)&(r>=5))))
    return rows
def run():
    so,dr=optical();rows,c=metadata()
    ir=infrared(positions(rows));t=sets(so,dr,ir)
    v=power(t)
    for f,z in [('so.csv',so),('dr.csv',dr),('ir.csv.gz',ir),('power.csv',v)]:
        file=QA/f
        if not file.exists():write(file,z)
        elif read(file)!=[{k:str(u)for k,u in x.items()}for x in z]:raise ValueError('replay drift '+f)
    print({k:len(v)for k,v in t.items()})
    for q in v:
        if q['noise']=='standard':
            print(q['rotation'],q['mass'],np.round([q[k]for k in ['D','R','pass64','pass65']],3))
if __name__=='__main__':run()
