"""Static alias, instrument and label reconciliation. No epochs or measurements requested."""
from xr_static import *
from ro_prior import R,norm,angle,pa,pq,csv_fields
from xr_metadata import TAB
EPOCHS=(1991.25,1999.5,2000.,2014.,2016.,2018.,2021.,2026.,2028.)
def inventory():
    available();p=XR/'history.json'
    if p.exists():raise ValueError('already frozen')
    stars=read(XR/'stars.csv')
    # The unmatched companion labels are only contamination checks, not new discovery sources.
    alias={s['tic']:{norm(x)for x in s['aliases'].split('|')+[s['tic'],s['source_id']]}for s in stars}
    wide='HD 99491|HD 099491|GJ 429|GJ 429 A|HIP 55846|83 Leo A|83 Leonis A|3812355328621651328'
    alias['363549734'].update(norm(x)for x in wide.split('|'))
    records=[]
    for file,fields in [('dace_harpn_meta','target_name target_catname ra_deg dec_deg'),('hades_stellar_params','Target SName ra dec')]:
        f=R/'rv_coord/data'/(file+'.parquet')
        tab=pq.read_table(f,columns=fields.split(),use_threads=False);names=fields.split()[:2]
        coords=np.array([tab[k].to_numpy()for k in fields.split()[-2:]],float)
        labels={norm(x)for col in names for x in tab[col].unique().to_pylist()}
        for s in stars:
            d=np.nanmin(np.stack([angle(s,*coords,y)for y in EPOCHS]),axis=0);res=sorted(labels&alias[s['tic']])
            records.append(dict(star=s['tic'],source=str(f),columns=fields,n=len(tab),min_arcsec=float(np.nanmin(d)),matches=res,digest=sha(json.dumps(tab.to_pydict(),sort_keys=True,default=str).encode())))
    role=[]
    for f in [*sorted((R/'rv_coord/locks').glob('*.json')),*[R/('rv_'+q)/'protocol/protocol_and_split_lock.json'for q in ('neid','south')]]:
        content=json.loads(f.read_bytes())
        for s in stars:
            matches=[]
            def scan(x):
                if isinstance(x,list):
                    for v in x:scan(v)
                if isinstance(x,dict):
                    for v in x.values():scan(v)
                if isinstance(x,(str,int))and norm(x)in alias[s['tic']]:matches.append(norm(x))
            scan(content)
            role.append(dict(star=s['tic'],name=str(f),digest=dig(f),matches=sorted(set(matches))))
    used=[]
    def tally(name,cols,values):
        m=Counter(tuple(r[k]for k in cols.split())for r in values)
        used.append(dict(name=name,fields=cols,n=len(values),labels=[[*v,count]for v,count in sorted(m.items(),key=lambda a:str(a[0]))]))
    x=H/'data/rv';src=x/'followup/dace/363549734.csv.gz'
    tally('dace','target_catname instrument_name instrument_group',csv_fields(src,'target_catname instrument_name instrument_group'.split()))
    for name,f,cols,label in [('cls',x/'cls6.parquet','CPS Inst',['164922','99492','99491']),('harps',x/'harps.parquet','main_id_simbad tel_object',['*  83 Leo B','*  83 Leo A']),('bank',x/'rvbank2/table4.parquet','Target',['HD99492','GJ429','HD99491']),('eso',R/'rv_coord/data/eso_p3_harps_post2017_meta.parquet','target_name',['HD099492','HD99492','HD099491','HD99491']),('esp',R/'rv_coord/data/eso_p3_espresso_meta.parquet','target_name',['G3812355294262255104','G3812355328621651328']),('prior',H/'results/rv_search/tests/native.parquet','tic source instrument version',[363549734,159019691])]:
        t=pq.read_table(f,columns=cols.split(),filters=[(cols.split()[0],'in',label)],use_threads=False).to_pylist()
        tally(name,cols,t)
    for name in ['targets','metadata','peaks']:
        f=H/('results/rv_search/forecast/'+name+'.csv')
        tally(name,'tic',[x for x in csv_fields(f,['tic'])if x['tic']in alias])
    for name in ['DACE','DACEonly','ESO','ESOonly']:
        f=H/('results/rv_search/tests/nights_'+name+'.csv')
        tally('nights_'+name,'tic source instrument',[x for x in csv_fields(f,['tic','source','instrument'])if x['tic']in alias])
    desc=list(map(json.loads,(XR/'fields.jsonl').read_text().splitlines()))
    if [x['path']for x in desc]!=TAB or any([t['key']for t in x['fields'][:2]]!=['recno','BJD']for x in desc):raise ValueError('metadata')
    v=read(XR/'intersections.csv')
    if len(v)!=10 or any(x['source'].startswith('K2')and (x['name']!='HD 99492'or x['sep']!='254.9095')for x in v):raise ValueError('K2 exception')
    out=dict(aliases={k:sorted(x)for k,x in alias.items()},hn=records,prior=role,labels=used,wide=wide,epic='201657610',k2_tic='363549748',k2_min_arcsec=254.9095)
    jwrite(p,out);print('guards',len(records),min(r['min_arcsec']for r in records),[r for r in role+records if r['matches']]);print([(x['name'],x['n'])for x in used])
if __name__=='__main__':inventory()
