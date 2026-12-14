"""Commit discovery-only two-minute rows and disjoint FFI test sector numbers."""
from revisit_inventory import *
import datetime
from astropy.io import fits
D=HERE
def cut(s):return set(map(int,str(s).split())) if pd.notna(s)else set()
def write(a,p):
    if p.exists():raise FileExistsError(p)
    a.to_csv(p,index=False,compression={'method':'gzip','mtime':0,'compresslevel':6}if p.suffix=='.gz'else None)
def plan():
    t=pd.read_csv(AUDIT/'assessment.csv.gz')
    t=t[(t.guard>=300)&~t.prior_ffi&(t.navail>0)].copy()
    assert len(t)==2533
    prior=pd.read_csv(AUDIT/'prior_fullframe.csv')
    missing=set(prior.tic)-set(pd.read_parquet(IDX/'coordinates.parquet',columns=['tic']).tic)
    assert missing=={425561469}
    # One older QLP star is absent from the two-minute index. Read static coordinates only.
    f=OLD/'data/sparse/425561469/qlp-s0013.fits'
    h=fits.getheader(f)
    pos=dict(tic=int(h['TICID']),ra=h['RA_OBJ'],dec=h['DEC_OBJ'])
    assert pos['tic']==425561469
    m=minsep(t[['ra16','dec16']].rename(columns={'ra16':'ra','dec16':'dec'}),pd.DataFrame([pos]))
    assert min(m)>300
    prior_hits=set(u['tic']for u in json.loads((D/'catalogue.json').read_bytes())['hits'])-{595087}
    t['flag']=np.select([t.known.astype(bool)|t.external.astype(bool)|t.transit_hosts.astype(bool)|t.tschudi.astype(bool)|t.eumemic.astype(bool),t.tic.isin(prior_hits),(t.ts>3900)|(t.rad>.55)],['prior-list','alias-review','stellar'],'search')
    write(t[['tic','source_id','flag','guard','oldsep','available','used']].sort_values('tic'),D/'checks.csv.gz')
    x=t[t.flag=='search'].copy()
    x['priority']=np.minimum(x.zs,6.)**.62*np.minimum(x.fscore,6.)**.38*(1+.12*np.log1p(x.navail))*(1+.16*(x.secmax>=97))*(1+.22*(x.ntce==0))*(1+.11*(x.rad<=.27))
    x=x.sort_values(['priority','tic'],ascending=[False,True])
    x['group']='discovery'
    x['group']=np.where(x.ntce>0,'TCE','noTCE')
    fields='tic source_id group batch priority n navail secmin secmax ra16 dec16 pmra pmdec parallax name_2mass tmag ts mass rad lum ruwe mk color prv prg pmg pem td hzmin hzmax ntce d1 hrnoise zs fscore used available'.split()
    assert (~x.tic.duplicated()).all() and (~x.source_id.duplicated()).all()
    v=pd.read_csv(AUDIT/'older.csv.gz')
    v=v[v.tic.isin(x.tic)].sort_values(['tic','sector'])
    g=pd.read_csv(AUDIT/'geometry.csv.gz')
    g=g[g.tic.isin(x.tic)&g.unseen].drop(columns=['file','overlap','unseen']).sort_values(['tic','sector'])
    assert not len(g.merge(v,on=['tic','sector']))
    assert len(g)==x.navail.sum() and len(v)==x.n.sum()
    assert (g.edge>=8).all()
    v['file']=v.file.astype(str)
    write(x[fields],D/'allocation.csv.gz')
    write(g,D/'reserve.csv.gz')
    write(v,D/'discovery.csv.gz')
    write(pd.read_csv(AUDIT/'guards.csv'),D/'guards.csv')
    c=pd.read_csv('survey/stars.csv',dtype={'sectors':'str','reserve':'str'})
    c=c[c.group=='control'].copy()
    c['train']=c.apply(lambda r:' '.join(map(str,sorted(cut(r.sectors)-cut(r.reserve)))),axis=1)
    assert not set(x.tic)&set(c.tic)
    write(c[['tic','source_id','train','rad','mass','ts','lum','td','prg','hzmin','hzmax']],D/'controls.csv')
    names=['allocation.csv.gz','reserve.csv.gz','discovery.csv.gz','guards.csv','controls.csv','checks.csv.gz','archive_inventory.json','catalogue.json','PLAN.md']
    files={s:dig(D/s)for s in names}
    code=['select_stars','revisit_inventory','revisit_release','revisit_catalog','revisit_design','mixed_search','mixed_review','get_lc','footprint','whiten','review','recovery']
    files.update({'../src/'+s+'.py':dig(D.parent/'src'/(s+'.py'))for s in code})
    obj=dict(utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),files=files,missing_prior_position=pos,minimum_arcsec=float(min(m)),eligible=len(t),reasons=t.flag.value_counts().to_dict(),search=len(x),controls=len(c),discovery=len(v),reserve=len(g),reserve_recent=g.loc[g.sector>=97].groupby('sector').size().to_dict(),with_tce=int((x.ntce>0).sum()))
    with (D/'lock.json').open('x') as out:out.write(json.dumps(obj,indent=1)+'\n')
    print({k:v for k,v in obj.items()if k not in ['utc','files','missing_prior_position']})
    print(dig(D/'lock.json'))
if __name__=='__main__':plan()
