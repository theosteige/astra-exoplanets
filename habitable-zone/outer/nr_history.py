"""Read-only, date-limited source guards against known legacy products. Never read RV fields."""
from nr_time import *
from co_time import dp_history,tdb
def scan(h):
    allowed(h);DATES.mkdir(exist_ok=True);p=DATES/'earlier.csv.gz';m=DATES/'earlier.json';u=DATES/'prior_ids.csv.gz'
    if m.exists():
        if (raw(m)['output'],raw(m)['ids'])!=(dig(p),dig(u)):raise ValueError('changed receipt')
        return
    src=[];out=[];a=selected();coords=np.array([pos(x,2016.)for x in a]);tree=cKDTree(coords)
    def receipt(n,k,records):src.append(dict(source=n,columns=k,n=len(records),projection=sha(json.dumps(records,sort_keys=True,default=str).encode())))
    for j,(label,f,ra,dec)in enumerate(banks()):
        fields=BANKS[j][1];assert label==BANKS[j][0]
        rawpos=pq.read_table(f,columns=[ra,dec],use_threads=False)
        aa,dd=(rawpos[k].to_numpy(zero_copy_only=False).astype(float)for k in [ra,dec])
        valid=np.flatnonzero(np.isfinite(aa+dd));d,ix=tree.query(vec(aa[valid],dd[valid]))
        hit=np.flatnonzero(d*206265.<180.);at=valid[hit];stars=ix[hit]
        assert len(hit)==41 and np.bincount(stars).tolist()==[16,25]
        x=pq.read_table(f,columns=fields.split(),use_threads=False).take(pa.array(at)).to_pylist();receipt(label,fields,x)
        for idx,r,z in zip(at,x,stars):
            if j==0:
                prod=key(r['adp_dpid']);jd=num(r['mjd_obs'])+2400000.5+num(r['exptime'],0.)/172800.;name=r['tel_object']
                if not np.isfinite(jd):jd=tdb(r['drs_bjd'])
            else:prod='';jd=tdb(r['BJD']);name=r['Target']
            out.append(dict(id=a[z]['id'],origin=label,record=int(idx),inst='HARPS',name=name,adp=prod,approx_jd=round(jd,9)))
    d=Path('../rv_neon/data')
    f=d/'holdout_dace/J02002+130.parquet';label,fields=BANKS[2]
    t=project(f,fields.split());assert len(t)==159;receipt(label,fields,t)
    for i,r in enumerate(t):
        jd=tdb(r['rjd'])
        out.append(dict(id='n01',origin=label,record=i,inst=r['instrument_name'],name='TZ Ari',adp='',approx_jd=round(jd,9)))
    label,fields=BANKS[3];names={'J02002+130':'n01','J06000+027':'n00'}
    t=pq.read_table(d/'carmenes_rvs.parquet',columns=fields.split(),filters=[('object','in',list(names))],use_threads=False).to_pylist()
    assert len(t)==108;receipt(label,fields,t)
    for i,r in enumerate(t):
        out.append(dict(id=names[r['object']],origin='CARMENES',record=i,inst='CARMENES',name=r['object'],adp='',approx_jd=round(tdb(r['bjd']),9)))
    f=Path('../rv_south/protocol/protocol_and_split_lock.json')
    if dig(f)!='8a455c4aebe1c4f1b7857b3e692237ceae45ea394cb6db4f06243788d87b830e':raise ValueError('southern source')
    y=raw(f)['targets'];assert len(y)==34
    q=[key(k)for star in y for field in BANKS[4][1].split()for lst in star[field].values()for k in lst]
    receipt(*BANKS[4],q)
    v=read(C/'dates/previous_ids.csv.gz');assert dig(C/'dates/previous_ids.csv.gz')==raw(C/'dates/past.json')['previous_ids']
    u0={x['adp']for x in v};w=sorted(u0|set(q)|{x['adp']for x in out if x['adp']})
    write(p,out);write(u,[dict(adp=k)for k in w]);jwrite(m,dict(utc=now(),lock=h,files=src,output=dig(p),ids=dig(u),southern=len(q),prior=len(u0)))
    print('legacy times',len(out),'prior ADP products',len(w),flush=True)
if __name__=='__main__':
    import sys
    scan(sys.argv[1])
