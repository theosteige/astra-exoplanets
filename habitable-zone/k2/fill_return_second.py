"""A second comparison sample, from old C18 pilot receipt metadata only."""
from fill_return_catalog import (PLAN,OUT,A,D,EP,INP,PDC_LOCK,sha,read,emit,sample,LOCK,json,np,pd,sys,offline,save)
from fill_return_data import roster,CONTROL_HASH

STAGE=PLAN/'challenge'
LOG=OUT/'challenge'
RESERVE=OUT/'external_comparison'
SCOPE='Only the second 100 already spent comparison stars at C18. No EPIC 211407372 access, pixels, external data or new epochs.'


def prepare():
    first=roster()
    control=read(PLAN/'control_stars.csv')
    assert len(first)==len(control)==100
    u=read(D/'sample.csv')
    r,=u.loc[u.epic.eq(str(EP))].itertuples()
    p=read(D/INP['pdc']);p=p[p.code.eq(18)]
    s=read(D/INP['sff']);s=s[s.code.eq(18)]
    a=read(D/INP['ev1']);a=a[(a.camp==18)&a.status.eq('available')].assign(directory='everest_light')
    b=read(D/INP['ev2']);b=b[(b.camp==18)&b.status.eq('available')].assign(directory='everest2')
    ev=pd.concat([a,b],ignore_index=True)
    assert len(ev)==366 and len(p)==len(s)==664 and set(ev.epic).issubset(s.epic)
    assert str(EP) not in set(p.epic)|set(s.epic)|set(ev.epic)
    q=u[u.epic.isin(ev.epic)&~u.known&u.control.isna()&(~u.epic.isin(first))].copy()
    q['dist']=np.hypot((q.ra-r.ra)*np.cos(np.deg2rad(r.dec)),q.dec-r.dec)*3600.
    assert q.dist.min()>11700. and set(q.train)=={'5 18'}
    q['dm']=(q.mag-r.mag).abs()
    raw=[]
    picked=control[['ra','dec']].values.tolist()
    for v in q.sort_values(['dm','epic']).itertuples():
        ra,de=np.array(picked).T
        a=np.sin(.5*np.deg2rad(ra-v.ra))**2*np.cos(np.deg2rad(de))*np.cos(np.deg2rad(v.dec))
        d=np.min(7200.*np.rad2deg(np.arcsin(np.sqrt(a+np.sin(.5*np.deg2rad(de-v.dec))**2))))
        if d<315.:continue
        picked.append([v.ra,v.dec])
        j,=p[p.epic.eq(v.epic)].itertuples()
        k,=s[s.epic.eq(v.epic)].itertuples()
        m,=ev[ev.epic.eq(v.epic)].itertuples()
        assert j.channel!=53 and sample()[int(v.epic)].train==(5,18)
        pdmeta=json.loads((A/'pdc'/f'{v.epic}_c18.json').read_bytes())
        sffmeta=json.loads((A/'train'/f'{v.epic}_c18.txt.json').read_bytes())
        emeta=json.loads((A/m.directory/f'{v.epic}_18.json').read_bytes())
        assert pdmeta['sha256']==j.sha256 and pdmeta['lock']==PDC_LOCK and pdmeta['channel']==j.channel
        assert sffmeta['sha256']==k.sha256 and sffmeta['lock']==LOCK and sffmeta['mode']=='train'
        assert emeta['sha256']==m.sha256 and emeta['url']==m.url
        assert all(int(h['camp'])==18 and str(h['epic'])==v.epic for h in (pdmeta,sffmeta,emeta))
        tag=D/('everest2'if m.directory=='everest2'else'everest')/'split.json'
        assert emeta['split']==sha(tag.read_bytes())
        raw.append(dict(epic=v.epic,tid=v.tid,ra=v.ra,dec=v.dec,role='independent_comparison',channel=j.channel,
            mag=v.mag,teff=v.t,dmag=v.dm,separation=v.dist,pair_prior=d,
            pdc=j.sha256,p_npz=pdmeta['npz'],p_url=pdmeta['url'],sff=k.sha256,s_url=sffmeta['url'],
            sub=m.directory,ev=m.sha256,e_npz=emeta['npz'],e_url=emeta['url'],ev_utc=emeta['utc']))
        if len(raw)==100:break
    f=pd.DataFrame(raw)
    assert len(f)==100 and f.epic.is_unique and not set(f.epic).intersection(first)
    emit(STAGE/'independent.csv',f)
    print('Metadata-only independent comparison roster',sha((STAGE/'independent.csv').read_bytes()))
    print(f[['mag','dmag','separation','pair_prior']].describe().round(2))


if __name__=='__main__':
    sys.addaudithook(offline)
    prepare()
