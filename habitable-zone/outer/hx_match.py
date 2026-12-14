"""Position and count-only feasibility for the HIRES March 2023 public release."""
from wx_meta import W
from uv_safety import *
from sp_positions import pos
HXR=Path('hires25')
def check():
    if (HXR/'time_lock.json').exists():raise FileExistsError
    HXR.mkdir(exist_ok=True);pa.set_cpu_count(1);pa.set_io_thread_count(1)
def ids25():
    f=W/'hires_counts.csv.gz'
    if dig(f)!=raw(W/'hires_counts.json')['output']:raise ValueError('identity snapshot')
    z=read(f)
    if len(z)!=1702 or sum(int(x['o_RV'])for x in z)!=78920:raise ValueError('catalogue')
    return z
def records():
    src=H/'data/rv'
    yield 't19',Path('../rv_coord/data/talor19_hires_stars_meta.parquet'),'Name ra dec Nobs','Name','Nobs','ra','dec'
    yield 'cls',src/'cls2.parquet','recno CPS SimbadName _RA _DE NRV Rad Mass Teff','CPS','NRV','_RA','_DE'
    yield 'harps',src/'stars.parquet','name ra dec nrv survey span sptype','name','nrv','ra','dec'
def catalog():
    check();z=ids25();positions=np.array([vec(num(r['RAJ2000']),num(r['DEJ2000']))for r in z])
    if not np.all(np.isfinite(positions)):raise ValueError('positions')
    old={};audits=[];mapping=[]
    for tag,f,cols,key,count,ra,de in records():
        data=fieldlist(f,cols.split());a=[r for r in data if np.isfinite(num(r[ra])+num(r[de]))and(tag!='harps'or r['survey']=='harps')]
        p=np.array([vec(num(q[ra]),num(q[de]))for q in a]);tree=cKDTree(p)
        d,j=tree.query(positions,k=2);d*=206265.
        audits.append(dict(source=tag,rows=len(data),eligible=len(a),columns=cols,projected=sha(json.dumps(data,sort_keys=True,default=str).encode()),n_close=int(sum(d[:,0]<=60.))))
        old[tag]=[(a[q[0]],d[i,0],d[i,1])for i,q in enumerate(j)]
    fields=raw(SP/'gcns.json')['fields'];f=H.parent/'data/derived/gcns.parquet'
    g=pq.read_table(f,columns=fields,use_threads=False)
    ra,dec,pmra,pmdec=[g[k].to_numpy().astype(float)for k in ['ra','dec','pmra','pmdec']]
    ix=np.flatnonzero(np.isfinite(ra+dec+pmra+pmdec)&(abs(dec)<89.95))
    # Match to source J2000 positions, accounting for proper motion from 2016.
    ra0=(ra[ix]-16.*pmra[ix]/(3600000.*np.cos(np.deg2rad(dec[ix]))))%360.;dec0=dec[ix]-16.*pmdec[ix]/3600000.
    tree=cKDTree(vec(ra0,dec0));d,j=tree.query(positions,k=2);d*=206265.
    pick=np.flatnonzero(d[:,0]<20.)
    gc=g.take(pa.array(ix[j[pick,0]])).to_pylist()
    gcmap={i:r for i,r in zip(pick,gc)}
    sc=H/'data/index/local.parquet';tid=pq.read_table(sc,columns=['tic','source_id'],filters=[('source_id','in',[r['source_id']for r in gc])],use_threads=False)
    tics=defaultdict(list)
    for t in tid.to_pylist():tics[t['source_id']].append(str(t['tic']))
    context=[]
    for i,x in enumerate(z):
        z0=dict(id='h%04d'%int(x['recno']),target_name=x['Name'],simbad=x['Simbad'],ra0=num(x['RAJ2000']),dec0=num(x['DEJ2000']),n25=int(x['o_RV']),span25=num(x['Timespan']))
        for tag,f,cols,key,count,ra,de in records():
            v,dist0,alt=old[tag][i];close=dist0<60.
            z0.update({tag+'_sep':round(dist0,5),tag+'_alt':round(alt,5),tag+'_name':str(v[key]).strip()if close else'',tag+'_n':int(v[count])if close else 0})
            if tag=='cls':
                for p0 in ['Mass','Rad','Teff']:z0['cls_'+p0]=v[p0]if close else''
            if tag=='harps':z0['harps_span']=v['span']if close else''
        h=gcmap.get(i)
        z0.update(gc_sep=round(d[i,0],6),gc_alt=round(d[i,1],6))
        z0.update(delta19=z0['n25']-z0['t19_n'],deltaCLS=z0['n25']-z0['cls_n'])
        mapping.append(z0)
        if h is None:continue
        a=dict(**z0,source_id=h['source_id'],tic=' '.join(sorted(tics[h['source_id']])),ra16=h['ra'],dec16=h['dec'],pmra=h['pmra'],pmdec=h['pmdec'],
               plx=h['parallax'],G=h['phot_g_mean_mag'],Kmag=h['k_m_2mass'],ruwe=h['ruwe'],ipd=h['ipd_frac_multi_peak'],tm=h['name_2mass'],**prop(h))
        a.update(u0=dist(positions[i],pos(a,2000.)))
        context.append(a)
    write(HXR/'inventory.csv.gz',mapping);write(HXR/'gcns.csv.gz',context);write(HXR/'projections.csv',audits)
    jwrite(HXR/'coverage.json',dict(utc=now(),gcns_fields=fields,matched=len(context),n=len(z),source=dig(W/'hires_counts.csv.gz'),labels=dig(HXR/'inventory.csv.gz'),stars=dig(HXR/'gcns.csv.gz')))
    print(len(mapping),len(context),'GCNS')
    for tag in ['t19','cls','harps']:
        print(tag,*[sum(x[tag+'_sep']<cut for x in mapping)for cut in [3.,10.,30.,60.]])
    for cut in (.45,.55,.7,1.):
        q=[r for r in context if r['mass']<cut and r['gc_sep']<=8. and r['gc_alt']>=10. and r['ruwe']<1.4 and r['ipd']<5]
        print('mass',cut,len(q),'N>=35',sum(r['n25']>=35 for r in q),'N>=50',sum(r['n25']>=50 for r in q),'n25-n19>=20:',sum(r['delta19']>=20 for r in q),'n25-nCLS>=20:',sum(r['deltaCLS']>=20 for r in q))
    for x in sorted([x for x in context if x['mass']<.7 and x['ruwe']<1.4 and x['gc_sep']<5. and x['n25']>=30],key=lambda q:-min(q['delta19'],q['deltaCLS']))[:30]:
        print(x['target_name'],round(x['mass'],2),x['n25'],x['t19_n'],x['cls_n'],x['harps_n'],round(x['pin'],1),round(x['pout'],1))
if __name__=='__main__':catalog()
