"""Geometric discovery and test sensitivity for confirmed inner hosts. No actual epochs."""
from ih_catalog import *
def model(r):
    sectors=np.array(sorted(map(int,r['sectors'].split())))
    n=len(sectors)
    if n<=4:k=n-1
    elif n==5:k=3
    elif n<10:k=round(.64*n)
    elif n<20:k=round(.63*n)
    else:k=sum(sectors<73)
    if r['hostname']=='Proxima Cen':k=sum(sectors<99)
    if r['hostname']=='TOI-6034':k=sum(sectors<83)
    s1,s2=sectors[:k],sectors[k:]
    rad,mass,T,lo,hi=[num(r[x])for x in ('st_rad','st_mass','sy_tmag','pin','pout')]
    if not np.isfinite(T)or lo>120. or k<2 or k==n:return
    sig=70.+90.*10**(.245*(T-8.))
    p=lo*(min(hi,120.)/lo)**((np.arange(96)+.5)/96.)
    phase=(np.arange(64)+.5)/64.
    def arrivals(sec):
        count=np.zeros((len(p),len(phase)))
        for t in (sec-1)*27.3:
            for x,y in [(.9,12.25),(14.25,25.9)]:
                count+=np.floor((t+y)/p[:,None]-phase)-np.floor((t+x)/p[:,None]-phase)
        return count
    d,h=[arrivals(x)for x in [s1,s2]]
    # Keep nominal resonances visible. Remove the named inner planets plus a narrow finite-span mask.
    known=np.array(list(map(float,r['periods'].split())))
    ok=np.min(abs(p[:,None]/known-1.),axis=1)>.003
    hours=.8*1.8149*rad*(p/mass)**(1./3.)
    use=(d>=3)&(h>=2)&ok[:,None]
    ts=(d>=2)&(h>=1)&ok[:,None]
    v=dict(tic=r['tic'],host=r['hostname'],gaia=r['gaia_dr3_id'],tran=r['has_transit'],rad=rad,mass=mass,T=T,sigma=sig,
           dn=k,hn=n-k,d=' '.join(map(str,s1)),h=' '.join(map(str,s2)),p0=lo,p1=min(hi,120.),known=r['periods'],
           geom=use.mean(),pair=ts.mean(),has_inventory=r['inventory'],guard=r['guard'],rv=r['rv'])
    for radius in [1.,1.6,2.3,2.5]:
        factor=.85*1e6*(radius/(109.076*rad))**2*np.sqrt(.85*hours)/sig
        sky=.00465047*(rad+radius/109.076)/(mass*(p/365.25)**2)**(1/3)
        z= np.minimum(factor[:,None]*np.sqrt(d)/8.,factor[:,None]*np.sqrt(h)/5.)
        key=str(round(10*radius))
        v['one'+key]=np.median(factor)
        v['full'+key]=(sky[:,None]*use*(z>=1.)).mean()
        v['half'+key]=(sky[:,None]*use*(z>=2.)).mean()
        v['pair'+key]=(sky[:,None]*ts*(z>=1.)).mean()
    v['score']=5*v['full10']+3*v['full16']+v['full23']+.2*v['pair16']+.1*v['pair25']
    return v
def rank():
    if (Y/'allocation.json').exists():raise ValueError('sealed')
    t=[model(x)for x in read(Y/'comparison.csv.gz')if x['guard']in ('','new-infr/observed.csv')]
    a=sorted([r for r in t if r],key=lambda x:-x['score'])
    write(Y/'power.csv',a)
    print(pd.DataFrame(a)[['host','tic','T','rad','dn','hn','sigma','p0','p1','geom','pair','one16','full16','full23','score']].round(4).head(22).to_string(index=False))
if __name__=='__main__':rank()
