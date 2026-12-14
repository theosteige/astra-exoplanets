"""Re-identify SPIRou stars in GCNS at the observation era, checking a J2000 alternative."""
from sp_meta import *
def dist(a,b):return 3600.*np.degrees(2*np.arcsin(np.clip(np.linalg.norm(np.asanyarray(a)-np.asanyarray(b),axis=-1)/2.,0.,1.)))
def move(ra,dec,u,v,year):
    dt=(year-2016.)/3600000.
    return vec(ra+dt*u/np.cos(np.radians(dec)),dec+dt*v)
def pos(row,yr):
    return move(num(row['ra16']),num(row['dec16']),num(row['pmra']),num(row['pmdec']),yr)
def qr():
    a=read(SP/'prior_positions.csv')
    for f in sorted(SP.glob('pos*.csv')):
        if raw(f.with_suffix('.json'))['output']!=dig(f):raise ValueError('bad positional receipt')
        a+=read(f)
    return a
def catalog():
    protect();pa.set_cpu_count(1);pa.set_io_thread_count(1)
    f=H.parent/'data/derived/gcns.parquet';h=H/'data/index/local.parquet'
    col='source_id ra dec parallax parallax_error pmra pmdec phot_g_mean_mag phot_bp_mean_mag phot_rp_mean_mag ruwe ipd_frac_multi_peak gcns_prob wd_prob name_2mass j_m_2mass k_m_2mass k_msig_2mass'.split()
    g=pq.read_table(f,columns=col,use_threads=False)
    ra,dec,u,v=[g[k].to_numpy().astype(float)for k in ('ra','dec','pmra','pmdec')]
    ix=np.flatnonzero(np.isfinite(ra+dec+u+v));p=vec(ra[ix],dec[ix]);tree=cKDTree(p)
    a=qr();q=np.asarray([sky(r)for r in a]);selections=tree.query_ball_point(q,r=330./206264.8)
    ids=sorted(set(int(ix[j])for jset in selections for j in jset))
    vs=g.take(pa.array(ids)).to_pylist()
    data=pq.read_table(h,columns=['tic','source_id','tmag','ra16','dec16'],use_threads=False,filters=[('source_id','in',[r['source_id']for r in vs])])
    mapping=defaultdict(list)
    for x in data.to_pylist():mapping[str(x['source_id'])].append(x)
    arr=[]
    for v in vs:
        tic=mapping[str(v['source_id'])]
        arr.append(dict(**v,tic=' '.join(str(x['tic'])for x in tic)))
    w=[dict(teff=x.split()[1],mk=x.split()[22])for x in Path('../ffi/mamajek.txt').read_text().splitlines()if x.startswith('M')and len(x.split())>=30 and x.split()[0].endswith('V')]
    write(SP/'gcns.csv',arr);write(SP/'sequence.csv',w)
    jwrite(SP/'gcns.json',dict(utc=now(),full=dig(f),local=dig(h),rows=len(arr),fields=col,output=dig(SP/'gcns.csv'),sequence=dig(SP/'sequence.csv')))
    print(len(vs),len(mapping))
def prop(v):
    k=num(v['k_m_2mass']);pl=num(v['parallax']);mk=k+5*np.log10(pl/100.)if pl>0 else np.nan
    m=10.**np.polynomial.polynomial.polyval(mk-7.5,[-.642,-.208,-.000843,.00787,.000142,-.000213])if 4.<mk<10.5 else np.nan
    rad=1.9515-.3520*mk+.01680*mk*mk if np.isfinite(m)else np.nan
    s=read(SP/'sequence.csv')
    teff=np.interp(mk,[num(x['mk'])for x in s],[num(x['teff'])for x in s])
    a=hz(rad,m,teff)
    return dict(MK=mk,mass=m,radius=rad,teff=teff,pin=a[0],prun=a[1],pmax=a[2],pout=a[3],K3=K(3.,np.sqrt(a[0]*a[3]),m),K10=K(10.,np.sqrt(a[0]*a[3]),m))
def join():
    z=raw(SP/'gcns.json')
    if z['output']!=dig(SP/'gcns.csv')or z['sequence']!=dig(SP/'sequence.csv'):raise ValueError('static data')
    gc=read(SP/'gcns.csv');old={idstring(t)for t in raw(SP/'history.json')['names']};out=[];rows=[]
    for r in qr():
        a=sky(r);cand=[]
        for v in gc:
            rec=dict(ra16=v['ra'],dec16=v['dec'],pmra=v['pmra'],pmdec=v['pmdec'])
            if dist(a,pos(rec,2016))>330.:continue
            d=[dist(a,pos(rec,yr))for yr in [2000.,2016.,2019.,2022.,2025.]]
            pm=np.hypot(num(v['pmra']),num(v['pmdec']))/1000.
            ident=dict(target_name=r['target_name'],n_obs=r['n_obs'],span=r['span_d'],old_mass=r.get('mass',''),old_teff=r.get('teff',''),prior_IR=int(idstring(r['target_name'])in old),
                 ra0=r['ra_deg'],de0=r['dec_deg'],**rec,source_id=v['source_id'],tic=v['tic'],tm=v['name_2mass'],plx=v['parallax'],pm=pm,J=v['j_m_2mass'],K=v['k_m_2mass'],sK=v['k_msig_2mass'],G=v['phot_g_mean_mag'],ruwe=v['ruwe'],ipd=v['ipd_frac_multi_peak'],
                 d00=d[0],d16=d[1],d19=d[2],d22=d[3],d25=d[4],dmin=min(d),**prop(v))
            if min(d)>max(30.,pm*3.+6.):continue
            cand.append(ident);rows.append(ident)
        if not cand:continue
        best=min(cand,key=lambda x:x['dmin']);nearest=min(best['d22'],best['d00'])
        amb=sum(x['dmin']<min(best['dmin']+10,12.)for x in cand)>1
        quality=best['dmin']<=max(6.,2.5*best['pm']) and not amb and .075<best['mass']<.62 and 2600<=best['teff']<=3900 and num(best['ruwe'])<1.5 and num(best['ipd'])<=10 and num(best['sK'])<.10
        out.append(dict(**best,neighbors=len(cand),ambiguous=int(amb),passes=int(quality)))
    write(SP/'options.csv',rows);write(SP/'sources.csv',out)
    print('matched',len(out),'of',len(qr()),'quality',sum(x['passes']for x in out))
    for r in out:
        if r['prior_IR']or not r['passes']and r['target_name']not in ('Gl699','Gl299','GJ3877','GJ1103'):continue
        print(r['target_name'],r['n_obs'],r['old_mass'],np.round([num(r[k])for k in 'mass pin pout d00 d22 K ruwe'.split()],2),r['tic'])
if __name__=='__main__':catalog();join()
