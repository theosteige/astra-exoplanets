"""Characterize overlaps at the star and instrument levels, without querying RV observations."""
from qr_viz import *
from nv_guard import keynames,locate,norm,roster,cKDTree
from nv_roster import hz,K
def run():
    stars,tiny,ref,pubs=sample()
    targets=defaultdict(list)
    for r in read(Q/'defaults.csv.gz')+read(Q/'refs.csv.gz'):
        if r['hostname']in stars:targets[r['hostname']].append(r)
    sid={k:set().union(*(keynames(x)for x in vals))for k,vals in targets.items()}
    tabs=roster();write(Q/'guard_sources.csv',[h for h,t in tabs])
    allhits=[];hits=defaultdict(list)
    for h,tab in tabs:
        label=defaultdict(set);xy=[];ind=[]
        for i,z in enumerate(tab):
            for name in z['names']:label[name].add(i)
            if z['xyz']is not None:xy.append(z['xyz']);ind.append(i)
        tree=cKDTree(xy) if xy else None
        for k,v in targets.items():
            q=locate(v[0]);ids=set().union(*(label[s]for s in sid[k]))
            if tree is not None and q is not None:ids.update(ind[i]for i in tree.query_ball_point(q,300./206265.))
            for i in sorted(ids):
                t=tab[i];y=t['xyz'];sep=round(np.linalg.norm(q-y)*206265.,2)if q is not None and y is not None else ''
                z=dict(host=k,source=h['source'],mode=h['usage'],inst=h['instrument'],sep=sep,aliases=' '.join(t['names']),names=' '.join(sorted(set(t['names'])&sid[k])))
                hits[k].append(z);allhits.append(z)
    write(Q/'guard.csv',allhits)
    low=[]
    for k,vals in sorted(targets.items()):
        s=vals[0];f=lambda key:next((num(x[key])for x in vals if num(x[key])>0.),np.nan)
        m=f('st_mass');r=f('st_rad');t=f('st_teff')
        p0,p1,p2,p3=hz(r,m,t)
        q=min((x for x in tiny if x['hostname']==k),key=lambda x:num(x['pl_rvamperr1']))
        e=num(q['pl_rvamperr1'])
        def modes(allowed):return ' '.join(sorted({x['source']for x in hits[k]if x['mode']in allowed}))
        low.append(dict(host=k,tic=s['tic_id'],gaia=s['gaia_dr3_id'],ra=s['ra'],dec=s['dec'],pmra=s['sy_pmra'],pmdec=s['sy_pmdec'],
            mass=m,radius=r,teff=t,pin=p0,pgh=p1,pmax=p2,pout=p3,control=q['pl_name'],P=q['pl_orbper'],K=q['pl_rvamp'],sigma=e,k3=K(3,np.sqrt(p0*p3),m),k10=K(10,np.sqrt(p0*p3),m),
            proxy=K(10,np.sqrt(p0*p3),m)/e,search=modes(('search','lock')),bank=modes(('bank',)),metadata=modes(('inventory',)),k2=modes(('k2',))))
    write(Q/'hosts.csv',low)
    print(len(low),'host stars',sum(not x['search']and not x['k2'] for x in low),'no prior selected',sum(not(x['search']or x['bank']or x['k2'])for x in low),'no prior downloaded')
    print([x['host']for x in low if not(x['search']or x['bank']or x['k2'])])
if __name__=='__main__':run()
