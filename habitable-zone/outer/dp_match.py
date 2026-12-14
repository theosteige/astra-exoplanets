"""Metadata-only cross-ID match. All identifiers retained as decimal strings."""
from dp_static import *
from itertools import combinations
def read_sources():
    q=json.loads((DP/'audit.json').read_bytes())
    for f,v in q['outputs'].items():
        if dig(DP/f)!=v:raise ValueError('provenance error '+f)
    return [read(DP/v)for v in ('stars.csv','catalog.csv.gz','peaks.csv.gz')]
def association(stars,cat):
    ra,dc,up,vp=[np.array([num(r[k])for r in cat])for k in ('ra','dec','pmra','pmdec')]
    assert len(set(r['source_id']for r in cat))==len(cat)and all(r['source_id'].isdigit()for r in cat)
    trees=cKDTree(sky(ra,dc));ld=[]
    for s in stars:
        center=sky(float(s['ra']),float(s['dec']));p=trees.query_ball_point(center,330./206264.806247)
        near=[];lo=1990.;hi=2028.
        for i in p:
            c=cat[i]
            xx=(num(s['ra'])-ra[i]+180)%360-180
            dx=xx*3600*np.cos(np.radians(dc[i]));dy=(num(s['dec'])-dc[i])*3600
            ref=(dx*up[i]+dy*vp[i])*1.e3/max(1.e-12,up[i]**2+vp[i]**2)
            yr=np.clip(ref+2016.,lo,hi)
            def d(year):return np.hypot(dx-(year-2016.)*up[i]*1.e-3,dy-(year-2016.)*vp[i]*1.e-3)
            near.append((d(yr),c['source_id'],yr,round(d(2000.),5),round(d(2016.),5),c['tics'],c['name_2mass']))
        near.sort()
        if not near:near=[(np.inf,'',np.nan,np.nan,np.nan,'','')]
        d0,g,yr,y0,y16,ts,tm=near[0]
        if len(near)>1:d1,g1=near[1][:2]
        else:d1,g1=np.inf,''
        allowed=d0<=2.5 and d1>max(3.,d0+2.)
        if s['gid'] and (g!=s['gid']or s['tic']not in ts.split('|')or y16>0.3):allowed=False
        if s['survey']=='irc'and s['name']=='Gl617B':allowed=False
        ld.append(dict(**s,nearest=g,ts=ts,tm=tm,at=round(yr,5),sep=round(d0,5),sep2000=y0,sep2016=y16,second=g1,next=round(d1,5),usable=int(allowed)))
    return ld
def pairs(idlist,peaks,tolerance=.02):
    groups=defaultdict(list);by={x['link']:x for x in idlist}
    for r in peaks:
        j=by[r['link']]
        if int(j['usable'])and not r['flag'].startswith('quarantine'):groups[j['nearest']].append(r)
    match=[];counts=[]
    for gid,vals in groups.items():
        labels={x['arm']for x in vals};sets=[(a,b)for a,b in combinations(sorted(labels),2)if not(set(a)&set(b))]
        if not sets:continue
        total=0;skip=0
        for y,z in combinations(vals,2):
            if set(y['arm'])&set(z['arm']):continue
            if {y['survey'],z['survey']}<={'prev','bank'}:
                skip+=1;continue
            total+=1
            a,b=(z,y) if z['link']<y['link']else(y,z)
            dist=abs(math.log(num(a['period'])/num(b['period'])))
            if not np.isfinite(dist) or dist>tolerance:continue
            d=dict(gid=gid,dlogP=round(dist,8))
            for row,suffix in [(a,'1'),(b,'2')]:
                for k in ('link','survey','arm','period','m','flag','known','quality'):
                    d[k+suffix]=row[k]
                d['name'+suffix]=by[row['link']]['name']
            match.append(d)
        counts.append(dict(gid=gid,labels='|'.join(sorted(set(by[r['link']]['name']for r in vals))),arms='|'.join(sorted(labels)),periods=len(vals),compared=total,skipped=skip))
    return sorted(match,key=lambda x:x['dlogP']),counts
def audit(save=False):
    s,c,p=read_sources();m=association(s,c)
    print('unmatched',Counter(x['survey']for x in m if not x['usable']))
    z,ct=pairs(m,p);print(len(m),len(c),len(p),len(ct),sum(x['compared']for x in ct),len(z))
    if save:
        for f,r in [('matches.csv',m),('pairs.csv',z),('volume.csv',ct)]:
            path=DP/f
            if path.exists():raise ValueError('existing')
            write(path,r)
    return m,z,ct
if __name__=='__main__':
    import sys
    m,z,t=audit('--save'in sys.argv)
    for v in z:
        if (v['known1']or v['known2']or v['flag1']or v['flag2']or 'other'in v['quality2']or 'unit'in v['quality1']):continue
        print(*(v[k]for k in ('name1','survey1','name2','survey2','period1','period2','m1','m2','dlogP','quality2')))
