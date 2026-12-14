"""Public alias, literature and imaging inventory for six additional systems. Catalog data only."""
from xg_model import *
import prior_art
from uf_prior import report
ACTIVE={233193964:22,118608254:4,200385493:4,124279525:3,147670988:5,352617553:4}
def identities():
    live();t=[r for r in read(X/'local.csv')if int(r['tic'])in ACTIVE]
    hist=read(X/'comparison.csv.gz');cases=read(X/'limits.csv')
    f=[];catalog=read(X/'ps.csv.gz');others=read(X/'orbits.csv')
    for q in t:
        k=q['tic'];i=int(k);r=next(j for j in hist if j['tic']==k)
        h=next(j for j in cases if j['tic']==k);nm=[v for v in catalog if v['tic_id'].split()[-1]==k]
        refs=list(dict.fromkeys(v['pl_refname'].split('/abs/')[-1].split('/')[0]for v in nm))
        key=lambda e:next((v[e]for v in nm if v[e]),'')
        ids={v['gaia_dr3_id'].split()[-1]for v in nm if v['gaia_dr3_id']}
        if ids and ids!={q['source_id']}:raise ValueError('Gaia')
        if r['guard']not in ('','new-infr/observed.csv')or num(q['sep'])>1.5:raise ValueError('overlap')
        sectors=list(map(int,r['sectors'].split()));j=ACTIVE[i]
        f.append(dict(**q,host=r['hostname'],hd=key('hd_name'),hip=key('hip_name'),refs=' '.join(refs),prior='|'.join(v['name']+' '+v['p']for v in others if v['tic']==k),
         tces=' '.join(t['period']for t in read(X/'public_tces.csv')if t['tic']==k),windows=h['ten_me'],d=' '.join(map(str,sectors[:j])),h=' '.join(map(str,sectors[j:]))))
    if len(f)!=len(ACTIVE):raise ValueError('matching')
    write(X/'identity.csv',sorted(f,key=lambda v:int(v['tic'])))
    for x in f:print(x['tic'],x['host'],x['prior'],x['tces'],x['hd'],x['hip'],x['refs'])
def metadata():
    live();prior_art.root=X/'public';prior_art.linked=lambda *args:[]
    loc=X/'metadata';loc.mkdir(exist_ok=True)
    for r in read(X/'identity.csv'):
        tic=int(r['tic'])
        if not (prior_art.root/r['tic']/'metadata.json').exists():
            for trial in (1,2):
                try:
                    prior_art.check(tic,r['host']);break
                except(json.JSONDecodeError,requests.RequestException)as exc:
                    print('public metadata failure',tic,trial,type(exc).__name__,flush=True)
                    if trial==1:time.sleep(9.)
        ra,de,x,y=[num(r[k])for k in ('ra16','dec16','pmra','pmdec')]
        for k in ['neighbors','sectors']:
            f=loc/(str(tic)+'_'+k+'.json')
            if f.exists():continue
            if k=='neighbors':
                req=dict(service='Mast.Catalogs.Tic.Cone',params=dict(ra=round(ra,8),dec=round(de,8),radius=.033),format='json',pagesize=900,page=1)
                u='https://mast.stsci.edu/api/v0/invoke';params=dict(request=json.dumps(req,separators=(',',':')))
            else:
                u='https://mast.stsci.edu/tesscut/api/v0.1/sector';params=dict(ra='%.8f'%(ra+7.*x/3.6e6/np.cos(np.radians(de))),dec='%.8f'%(de+7.*y/3.6e6))
            d,b=get(u,params,45)
            if d.get('status')!=200:raise ValueError('static lookup unavailable')
            q=json.loads(b)
            if k=='sectors':rows=[{z:int(row[z])for z in ('sector','camera','ccd')}for row in q.get('results',[])]
            else:
                if q['status']!='COMPLETE'or len(q['data'])>=900:raise ValueError('cone')
                rows=[{z:row.get(z)for z in ('ID','GAIA','TWOMASS','ra','dec','pmRA','pmDEC','Tmag','rad','mass','Teff','objType','disposition')}for row in q['data']]
            jwrite(f,dict(origin=d,rows=rows))
            print(tic,k,len(rows),flush=True);time.sleep(1.2)
def public():
    live();rows=read(X/'identity.csv');extra={};audit=[]
    for r in rows:
        r['tm']=r['name_2mass'];k=r['tic']
        d=json.loads((X/'public'/k/'metadata.json').read_bytes())
        names=[s.strip()for s in d['names'].split(',')if not s.strip().startswith(('TIC ','Gaia ','2MASS '))]
        for name in list(names):
            if name.startswith(('GJ ','Gl ')):names+=[z+name.split(' ',1)[1]for z in ('GJ','GL ','Gl ','Gliese ')]
            elif name.startswith(('LHS ','HIP ','UCAC4 ','WISE ','HD ','Wolf ')):names.append(name.replace(' ',''))
        extra[k]=sorted(set(names+[r['host']]))
        info=dict(tic=k,gaia=r['source_id']in d['names'],twomass=r['tm']in d['names'],names=d['names'],tags=d['tags'],periods=d['planet_parameters'],uploads=d['uploaded_files'])
        audit.append(info);print(k,info['gaia'],info['twomass'],len(info['uploads']),info['tags'])
    jwrite(X/'public.json',audit)
    out=X/'claims.json'
    if not out.exists():jwrite(out,report(rows,extra))
    z=json.loads(out.read_bytes())
    for k,h in z['hits'].items():print(k,[a for a in h if a[0]not in ('known.csv','ps_compact.csv','catalogue-mask')][:15])
if __name__=='__main__':identities();metadata();public()
