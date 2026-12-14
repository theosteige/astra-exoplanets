"""Register a chronological APF-only split for GJ 687. No measurement queries."""
from pf_window import *
def subset(which='discovery'):
    return [x for x in read(F/'parts.csv')if x['role']==which]
def selector(a):
    rec=sorted({int(x['recno'])for x in a})
    if not rec or len(a)!=len(rec):raise ValueError('records')
    runs=np.split(rec,np.flatnonzero(np.diff(rec)>1)+1)
    return ','.join(str(x[0])if len(x)==1 else str(x[0])+'..'+str(x[-1])for x in runs)
def gap(p,mr,ctrl,ecc=True):
    # Separation of radial excursions in units of mutual Hill radius, at the minimum masses.
    # Only a flag, not the sufficient Hill criterion for eccentric or inclined systems.
    z=np.array(p)**(2./3.);minimum=np.full_like(z,np.inf)
    for r in ctrl:
        a=num(r['pl_orbper'])**(2./3.);mass=num(r['pl_bmasse']);e=num(r['pl_orbeccen'])if ecc else 0.
        hill=.5*(z+a)*((mr+mass)/(3.*.4*332946.))**(1./3.)
        sep=np.where(z<a,(1.-e)*a-z,z-(1.+e)*a)/hill
        minimum=np.minimum(minimum,sep)
    return minimum
def prep():
    if (F/'allocation.json').exists():raise FileExistsError
    r=authorize(CODE)[0];assert r['host']=='GJ 687'
    h=read(F/'hosts.csv')[0];ctrl=controller(h);assert len(ctrl)==2
    dates=times();hist=read(F/'historical.csv.gz');earlier=[x for x in hist if x['host']==r['host']]
    table=rows(r,dates,hist)
    a=read(F/'overlap.csv');props={x['recno']:x for x in read(F/'proposals.csv')if x['id']=='p00'}
    labels=[]
    for q in a:
        role=props[q['recno']]['proposal']if q['id']=='p00'and q['fresh']=='1'else 'exclude'
        if role!='exclude'and not(q['host']==r['host']and q['inst']=='APF'and num(q['nearest'])>.6):raise ValueError('unexpected discovery or reserve')
        labels.append(dict(**q,role=role))
    assert Counter(x['role']for x in labels)==dict(discovery=84,reserve=64,exclude=782)
    write(F/'parts.csv',labels)
    x=subset();y=subset('reserve')
    td,th=[np.array([num(u['jd'])for u in v])for v in (x,y)]
    assert td.max()<th.min()-.55
    dist=[]
    for lab in sorted({z['bank']for z in earlier}|{'all-other-Keck'}):
        days=np.array([num(z['jd'])for z in (table if lab=='all-other-Keck'else earlier)if z.get('inst')=='KECK' or z.get('bank')==lab])
        dmin=float(np.min(abs(td[:,None]-days)));hmin=float(np.min(abs(th[:,None]-days)))
        assert min(dmin,hmin)>.6
        dist.append(dict(bank=lab,n=len(days),first=days.min(),last=days.max(),discovery_gap=dmin,reserve_gap=hmin))
    write(F/'distance.csv',dist)
    print('chronological gap',th.min()-td.max(),'discovery',selector(x),flush=True)
    geom=[z for z in read(F/'phase.csv.gz')if z['id']=='p00'];p=np.array([num(z['p'])for z in geom])
    g=[gap(p,m,ctrl,e)for m in [3.,10.]for e in [True,False]]
    clocks=[38.142,727.562,58.48,60.8]
    freqs={('orbital_'if i<2 else 'rotation_')+str(c)+'_'+str(k)+'_'+str(j):abs(k/c+j/365.2569)
        for i,c in enumerate(clocks)for k in [.5,1.,2.]for j in [-1,0,1]}
    support=[]
    for j,x in enumerate(geom):
        f=1./p[j];k=min(freqs,key=lambda k:abs(freqs[k]-f));sep=abs(freqs[k]-f)*np.ptp(td)
        support.append(dict(p=p[j],geometry=x['valid'],hill_3_e=g[0][j],hill_3_c=g[1][j],hill_10_e=g[2][j],hill_10_c=g[3][j],
                            closest_clock=k,rayleigh=sep,proxy_d=x['z10_d'],proxy_r=x['z10_h']))
    write(F/'stability.csv.gz',support)
    for flag in [0.,.5,1.]:
        q=[v for v in support if v['geometry']=='1' and v['hill_10_e']>=2.*np.sqrt(3.) and v['rayleigh']>=flag]
        print('clear',flag,len(q),max([num(v['proxy_d'])for v in q],default=0),max([num(v['proxy_r'])for v in q],default=0))
def dry():
    r=authorize(CODE)[0];a=subset();spec=selector(a)
    opts={'-source':r['path'],'-out':r['fields'],'-out.max':str(len(a)+1),'Name':'GJ687','recno':spec}
    d,b=get(BASE,opts,45)
    if d.get('status')!=200:raise ValueError('selector')
    got=parse(dict(r,expected=str(len(a))),b);old={v['recno']:v for v in a}
    for z in got:
        x=old.pop(str(z['recno']))
        if z['stamp']!=x['stamp']or z['inst']!='APF':raise ValueError('label')
    if old:raise ValueError('missing records')
    jwrite(F/'selector.json',dict(d,lock=CODE,filter=spec,n=len(a)));print('verified',len(got))
if __name__=='__main__':prep();dry()
