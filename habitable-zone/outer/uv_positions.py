"""Join static stellar identifiers, nominal HZ and expected semi-amplitudes only."""
from sp_positions import *
from uv_roster import UV
def source_catalog():
    v=read(UV/'b19.csv');a=read(UV/'z09.csv');out=[]
    for q in v:
        z=sorted([(float(dist(vec(num(q['_RA']),num(q['_DE'])),vec(num(r['_RA']),num(r['_DE'])))),i)for i,r in enumerate(a)])
        sep,i=z[0];r=a[i]
        if sep>5. or z[1][0]<30. or int(q['Nobs'])!=int(r['N']):raise ValueError(q['Star'])
        out.append(dict(target_name=r['Name'],label=q['Star'],alias=q['ZName'],alt=r['OName'],sptype=q['SpType'],
           ra0=q['_RA'],de0=q['_DE'],pmra0=r['pmRA'],pmdec0=r['pmDE'],mass0=r['Mass'],n0=r['N'],T0=r['T'],
           separation=round(sep,4),plx0=r['plx']))
    return out
def catalog():
    if (UV/'gcns.json').exists():raise FileExistsError
    pa.set_cpu_count(1);pa.set_io_thread_count(1)
    f=H.parent/'data/derived/gcns.parquet';h=H/'data/index/local.parquet'
    meta=raw(SP/'gcns.json');cols=meta['fields']
    g=pq.read_table(f,columns=cols,use_threads=False)
    ra,dec,u,v=[g[k].to_numpy().astype(float)for k in ('ra','dec','pmra','pmdec')]
    ix=np.flatnonzero(np.isfinite(ra+dec+u+v));tree=cKDTree(vec(ra[ix],dec[ix]))
    loc=np.array([vec(num(a['ra0']),num(a['de0']))for a in source_catalog()])
    ids=sorted({int(ix[j])for group in tree.query_ball_point(loc,r=330./206264.8)for j in group})
    a=g.take(pa.array(ids)).to_pylist()
    lookup=pq.read_table(h,columns=['tic','source_id'],use_threads=False,filters=[('source_id','in',[z['source_id']for z in a])])
    mapping=defaultdict(list)
    for v in lookup.to_pylist():mapping[v['source_id']].append(str(v['tic']))
    write(UV/'gcns.csv',[dict(**z,tic=' '.join(sorted(mapping[z['source_id']])))for z in a])
    jwrite(UV/'gcns.json',dict(utc=now(),positions=len(a),previous_reference=dig(SP/'gcns.json'),projection=dig(UV/'gcns.csv')))
def check():
    if raw(UV/'gcns.json')['projection']!=dig(UV/'gcns.csv'):raise ValueError
    data=read(UV/'gcns.csv');sources=source_catalog();hits=[];miss=[]
    for x in sources:
        q=vec(num(x['ra0']),num(x['de0']));candidates=[]
        for v in data:
            s=dict(ra16=v['ra'],dec16=v['dec'],pmra=v['pmra'],pmdec=v['pmdec'])
            ds=dist(q,pos(s,2000.))
            if ds>15.:continue
            candidates.append(dict(**s,d00=ds,plx=v['parallax'],source_id=v['source_id'],tic=v['tic'],tm=v['name_2mass'],G=v['phot_g_mean_mag'],magK=v['k_m_2mass'],
                            sigmaK=v['k_msig_2mass'],ruwe=v['ruwe'],multi=v['ipd_frac_multi_peak'],**prop(v)))
        if not candidates:miss.append(x);continue
        best=min(candidates,key=lambda z:z['d00'])
        good=len(candidates)==1 and best['d00']<1.2 and .075<=best['mass']<=.69 and 2600.<=best['teff']<=4090.
        hits.append(dict(**x,**best,nmatch=len(candidates),valid=int(good)))
    write(UV/'identities.csv',hits)
    if miss:write(UV/'missing.csv',miss)
    print('seen',len(sources),'identified',len(hits),'missing',[x['label']for x in miss])
    for r in hits:
        if int(r['n0'])>=20:print(r['target_name'],r['label'],r['n0'],r['tic'],r['valid'],np.round([num(r[k])for k in ('d00','mass','pin','pout','K3','K10','ruwe')],3))
if __name__=='__main__':catalog();check()
