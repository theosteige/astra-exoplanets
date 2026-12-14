"""Propagated, multi-epoch cross-ID, neighbor and archival opportunity checks."""
from xg_meta import *
from ih_prior import xy,sep
def field():
    live();rows=read(X/'identity.csv');expr=[];scope=set()
    for t in rows:
        ra,dec,pmra,pmdec=[num(t[k])for k in ('ra16','dec16','pmra','pmdec')]
        # Kapteyn moves nearly 9 arcsec per year.
        for yr in ([2000.,2016.,2024.]if t['tic']=='200385493'else[2016.]):
            a=ra+(yr-2016.)*pmra/3.6e6/np.cos(np.radians(dec));d=dec+(yr-2016.)*pmdec/3.6e6
            expr.append("1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',%.9f,%.9f,0.030))"%(a,d))
    base='https://gea.esac.esa.int/tap-server/tap/sync'
    qry='SELECT source_id,ra,dec,pmra,pmdec,parallax,phot_g_mean_mag,bp_rp,ruwe,ipd_frac_multi_peak,duplicated_source,non_single_star FROM gaiadr3.gaia_source WHERE ('+' OR '.join(expr)+')'
    out=X/'neighbors.csv.gz';meta=X/'neighbors.json'
    if not meta.exists():
        d,b=get(base,dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=qry),80)
        if d.get('status')==200 and b.lower().startswith(b'source_id,ra,dec,'):
            out.write_bytes(gzip.compress(b,mtime=0));d['table']=dig(out)
        jwrite(meta,d)
    if not out.exists()or dig(out)!=json.loads(meta.read_bytes())['table']:raise ValueError('Gaia catalogue')
    a=pd.read_csv(out);u=pd.read_csv(X/'identity.csv')
    years=list(np.arange(2018.,2028.,.25));c=[]
    q=xy(a.ra.values,a.dec.values,a.pmra.values,a.pmdec.values,years=years)
    p=xy(u.ra16.values,u.dec16.values,u.pmra.values,u.pmdec.values,years=years)
    m=np.min([sep(i,j)for i,j in zip(p,q)],axis=0)
    for i in range(len(u)):
        selfsel=(a.source_id==u.source_id.iloc[i]).values
        if selfsel.sum()!=1 or m[i,selfsel][0]>.5:raise ValueError('DR3')
        delta=a.phot_g_mean_mag.values-a.phot_g_mean_mag.values[selfsel][0]
        idx=np.where((m[i]<=85.)&~selfsel)[0]
        for j in idx:c.append(dict(tic=int(u.tic.iloc[i]),source_id=int(a.source_id.iloc[j]),min_arcsec=float(m[i,j]),dG=delta[j],rough_eclipse_upper_ppm=1.e6/(1.+10**(.4*delta[j])),pm_missing=bool(pd.isna(a.pmra.iloc[j]))))
        print('DR3',u.tic.iloc[i],len(idx),sorted((round(float(m[i,j]),1),round(float(delta[j]),2))for j in idx if delta[j]<8.)[:5])
    write(X/'contrast.csv',sorted(c,key=lambda x:(x['tic'],x['min_arcsec'])))
def motion():
    live()
    fields='tic source_id ra16 dec16 pmra pmdec ruwe ipd_frac_multi_peak ntce name_2mass tmag sep'.split()
    prior=H/'data/index/local.parquet';aliases=[]
    for t in read(X/'identity.csv'):
        tic=int(t['tic'])
        rows=pq.read_table(prior,columns=fields,filters=[('source_id','=',int(t['source_id']))],use_threads=False).to_pylist()
        if len(rows)!=1 or int(rows[0]['tic'])!=tic:print('DR3/TIC multiplicity',tic,[v['tic']for v in rows])
        mast=json.loads((X/'metadata'/(str(tic)+'_neighbors.json')).read_bytes())['rows']
        if tic==200385493 and not any(int(x['ID'])==tic for x in mast):
            f=X/'metadata'/'kapteyn_additional.json'
            if not f.exists():
                req=dict(service='Mast.Catalogs.Tic.Cone',params=dict(ra=round(num(t['ra16']),8),dec=round(num(t['dec16']),8),radius=.055),format='json',pagesize=1400,page=1)
                u='https://mast.stsci.edu/api/v0/invoke';d,b=get(u,dict(request=json.dumps(req,separators=(',',':'))),45)
                q=json.loads(b)
                if q['status']!='COMPLETE'or len(q['data'])>=1400:raise ValueError('cone')
                q=[{z:x.get(z)for z in ('ID','GAIA','TWOMASS','ra','dec','pmRA','pmDEC','Tmag','rad','mass','Teff','objType','disposition')}for x in q['data']]
                jwrite(f,dict(origin=d,rows=q))
            mast=json.loads(f.read_bytes())['rows']
        others=[v for v in mast if str(v['GAIA'])==t['source_id']or str(v['TWOMASS'])==t['name_2mass']or int(v['ID'])==tic]
        if len(others)!=1 or int(others[0]['ID'])!=tic:print('multiple TIC',tic,[(x['ID'],x['TWOMASS'],x['GAIA'])for x in others])
        aliases.append(dict(tic=tic,two_mass=t['name_2mass'],gcns=rows,records=others))
    jwrite(X/'motion.json',dict(catalog=dig(prior),aliases=aliases))
if __name__=='__main__':field();motion()
