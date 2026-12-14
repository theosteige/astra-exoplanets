"""Screen additional Kepler clocks using only discovery samples and catalogue data."""
from kepler_review import *
from public_records import lookup
import catalog_audit as ca
from urllib.parse import urlencode
import re
def calendar():
    # Discovery-only cadences of benchmark systems stand in for proposal windows.
    ctl={}
    for r in verify()[0].query('control').itertuples():
        for m,t,*_ in unpack_kepler(r):ctl.setdefault(int(m['QUARTER']),[]).append(t)
    assert set(ctl)==set(range(1,18))
    return {s:sorted(ts,key=len)[-1]for s,ts in ctl.items()}
def cohort(folder,maximum):
    dest=LAB/folder
    dest.mkdir(exist_ok=True)
    path=dest/'selection.csv'
    assert not path.exists()
    seen={r['KIC']for p in LAB.glob('*/prospective.json')for r in json.loads(p.read_bytes())['targets']}
    d=pd.read_csv(VIEW/'ranking.csv')
    keep=(d.sign==1)&~d.KIC.isin(seen)&~d.possible_tce&(d.tce_n<=1)&(d.p_chi<2.18)&(d.p_rms<1.35)&(d.opp<7.55)&(d.p_z>6.)&(d.q_z>4.6)&(d.s_z>5.)&(d.dr>.42)&(d.dr<1.35)&(d.P<d.pem)&(d.P>d.prv)&(d.p_drop>4.1)&(d.rating>=5.66)
    c=calendar()
    def coverage(r):
        out=[]
        for s in map(int,r.test.split()):
            t=c[s];mid=r.T+round((np.mean(t)-r.T)/r.P)*r.P
            if min(abs(t-mid))<r.D:out.append(s)
        return out
    x=d[keep].drop_duplicates('KIC').copy()
    visits=[coverage(r)for r in x.itertuples()]
    x['approximate_test']=' '.join([]) if not visits else [' '.join(map(str,v))for v in visits]
    x['expected_events']=list(map(len,visits))
    x['expected_z']=x.p_z*np.sqrt(x.expected_events/x.p_n)
    x=x[(x.expected_events>=2)&(x.expected_z>=3.4)].iloc[:maximum]
    x.to_csv(path,index=False)
    print(len(x),' '.join(map(str,x.KIC)),flush=True)
def lookup_kic(r):
    k=r.KIC;p=META/'ids'/f'{k}.tsv'
    url='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?'+urlencode({'-source':'IV/39/tic82','-c':f'{r.ra:.8f} {r.dec:+.8f}','-c.rs':'15',
            '-out':'TIC,RAJ2000,DEJ2000,GAIA,KIC,2MASS,Tmag,Teff','-out.add':'_r','-out.max':'300'})
    b=fetch(p,url)
    if not b:return dict(KIC=k,error='failed')
    rec=[line for line in b.decode().splitlines()if line.strip() and not line.startswith('#')]
    if len(rec)<4:return dict(KIC=k,error='empty')
    head=[a.strip()for a in rec[0].split('\t')]
    tab=[dict(zip(head,(q.strip()for q in row.split('\t'))))for row in rec[3:]]
    data=[z for z in tab if z.get('TIC','').isdigit()]
    if not data:return dict(KIC=k,error='no TIC')
    row=sorted(data,key=lambda z:(z.get('KIC')!=str(k),float(z['_r'])))[0]
    if float(row['_r'])>3.:return dict(KIC=k,error='loose match')
    tic=int(row['TIC'])
    lookup(tic)
    out=dict(kic=k,tic=tic,nearest=row,nearby=[u['TIC']for u in data if u['TIC']!=str(tic)],sha256=hashf(p),url=url)
    d=Path('refs/records')/str(tic)
    if (d/'exofop.json').is_file():
        j=json.loads((d/'exofop.json').read_bytes())
        out['aliases']=j['basic_info']['star_names']
        out['tag_fields']={n:v for n,v in j.items()if 'tag'in n.lower()or 'community'in n.lower()}
        out['planet_rows']=len(j.get('planet_parameters',[]))
        out['files']=[{a:q.get(a)for a in ['fid','ftag','ftype','fname','fdesc','fplname','ftoi']}for q in j.get('files',[])]
        out['source']={name:json.loads((d/(name+'.meta')).read_bytes())for name in ['exofop.json','exofop.html.gz','ps.csv','toi.csv']if (d/(name+'.meta')).is_file()}
    return out
def aliases(folder):
    d=LAB/folder;x=pd.read_csv(d/'selection.csv')
    with ThreadPoolExecutor(2) as p:eff=list(p.map(lookup_kic,x.itertuples()))
    (d/'identities.json').write_text(json.dumps(eff,indent=2)+'\n')
    terms=ca.query([m['tic']for m in eff if 'tic'in m])
    for r,v in zip(x.itertuples(),eff,strict=True):
        k=r.KIC;tic=v.get('tic',k)
        for s in [str(k),'KIC '+str(k),'kplr'+str(k).zfill(9),str(r.tm_designation).replace('2MASS J',''),str(v.get('nearest',{}).get('GAIA',''))]:
            if len(s)>=7:terms[s.encode()]=tic
    ca.audit(terms,'kepler_'+folder)
def fit_set(folder):
    d=LAB/folder;x=pd.read_csv(d/'selection.csv')
    for r in x.itertuples(index=False):
        characterize(folder,r.KIC,1,r.rank)
        characterize(folder,r.KIC,-1,1,modes=('primary',))
if __name__=='__main__':
    op,name=sys.argv[1:3]
    if op=='select':cohort(name,int(sys.argv[3]))
    elif op=='aliases':aliases(name)
    elif op=='fit':fit_set(name)
