"""Resolve Southern RV protocol identity metadata while keeping all historical IDs intact."""
from dp_buckets import *
def positions(ra,dec,pmra,pmdec,year):
    a=np.radians(np.asarray(ra,float));d=np.radians(np.asarray(dec,float))
    w=np.asarray(pmra,float)*(year-2016.)/206264806.247;v=np.asarray(pmdec,float)*(year-2016.)/206264806.247
    u=np.stack([np.cos(a)*np.cos(d)-np.sin(a)*w-np.cos(a)*np.sin(d)*v,np.sin(a)*np.cos(d)+np.cos(a)*w-np.sin(a)*np.sin(d)*v,np.sin(d)+np.cos(d)*v],-1)
    return u/np.linalg.norm(u,axis=-1,keepdims=True)
def arc(u,v):
    return np.rad2deg(2*np.arcsin(np.clip(np.linalg.norm(u-v,axis=-1)/2,0,1)))*3600.
def loc(r,year=2016.):
    return positions(num(r['ra']),num(r['dec']),num(r['pmra'],0.),num(r['pmdec'],0.),year)
def state():
    south=read(DST/'south.csv');b=sum([read(DST/f'bucket{j}.csv')for j in range(3)],[])
    g=read(DST/'gcns.csv');tc=read(DST/'tic8.csv')+(read(DST/'star643.csv')if(DST/'star643.csv').exists()else[])
    idx=read(DST/'tic_local.csv')
    extra643,=[v for v in read(DST/'star643_viz.csv')if v['2MASS']=='16552527-0819207']
    tc.append({k:extra643[z]for k,z in zip('ID GAIA ra dec Tmag pmRA pmDEC TWOMASS'.split(),'TIC GAIA RAJ2000 DEJ2000 Tmag pmRA pmDE 2MASS'.split())})
    prior={(x['tic'],x['gaia_dr3_id'].split()[-1])for x in read(DST/'priors.csv')}
    for f in [DST/'star643_viz.json',DST/'gj367.json',DST/'tic8.json',DST/'gcns.json',*sorted(DST.glob('bucket*.json'))]+([DST/'star643.json']if (DST/'star643.json').exists()else[]):
        d=json.loads(f.read_bytes())
        if type(d)==list:d=d[-1]
        for k,v in d.get('outputs',{}).items():assert dig(DST/k)==v
        if 'output'in d or 'digest'in d:assert dig(f.with_suffix('.csv'))==d.get('output',d.get('digest'))
    db={v['source_id']:v for v in b}
    extra=read(DST/'gj367.csv')
    for v in extra:
        if v['Source']!='5412250540681250560':continue
        db[v['Source']]=dict(zip(('source_id','ra','dec','pmra','pmdec','phot_g_mean_mag','parallax','ruwe'),v.values()))
    catalog={r['source_id']:r for r in g}
    assert len(south)==34 and len(db)==41 and len(catalog)==34 and set(catalog)<=set(db)
    bucket=[];full=[];cross=[];linked=defaultdict(set);tic_conflicts=defaultdict(set)
    for t in tc:
        pt=sky(num(t['ra']),num(t['dec']))
        neighbors=sorted((arc(loc(j,2000.),pt),k)for k,j in db.items())
        distance,gid=neighbors[0];other=neighbors[1][0]
        same=(t['GAIA']==gid);tm=catalog.get(gid,{}).get('name_2mass','')
        same_2m=bool(tm and tm==t['TWOMASS'])
        previous=next((v['source_id'] for v in idx if v['tic']==t['ID']),'')
        dpm=np.hypot(num(t['pmRA'])-num(db[gid]['pmra']),num(t['pmDEC'])-num(db[gid]['pmdec']))
        by_pub=(t['ID'],gid) in prior and dpm<2.
        valid=distance<1.5 and other>distance+1. and(same or same_2m or by_pub)
        if valid:linked[gid].add(t['ID'])
        if previous and previous!=gid:tic_conflicts[previous].add(t['ID'])
        cross.append(dict(tic=t['ID'],dr2=t['GAIA'],tic_2mass=t['TWOMASS'],local_dr3=previous,likely_dr3=gid,astro_sep=round(distance,5),next=round(other,5),dr3_2mass=tm,dr2_number_agrees=int(same),published=int(by_pub),dpm_masyr=round(dpm,4),two_mass_agrees=int(same_2m),linked=int(valid),local_conflict=int(bool(previous and previous!=gid))))
    for x in south:
        label=x['target_name'];f=x['gaia_source_id'];lo,hi=range_for(f)
        z=[d for d in b if lo<=int(d['source_id'])<=hi]
        assert z and all(str(int(float(w['source_id'])))==f for w in z)
        origin=sky(num(x['ra_deg']),num(x['dec_deg']));matches=[]
        if label=='GJ367':z+=[db['5412250540681250560']]
        for row in z:
            gid=row['source_id'];real=gid in catalog
            delta=int(gid)-int(f)
            old=arc(origin,loc(row,2016.))
            minpos,at=min((arc(origin,loc(row,yr)),yr)for yr in np.arange(2000.,2028.01,.25))
            gd=abs(num(x['gmag'])-num(row['phot_g_mean_mag']))
            rd=abs(num(x['ruwe'])-num(row['ruwe']))
            match=gd<.011 and (rd<.012 or not np.isfinite(rd)) and lo<=int(gid)<=hi
            if match:matches.append(gid)
            if real:
                gc=catalog[gid]
                assert arc(loc(gc),loc(row))<.02
            bucket.append(dict(target=label,archived=f,low=lo,high=hi,dr3=gid,in_interval=int(lo<=int(gid)<=hi),offset=delta,gcns=int(real),parallax=row['parallax'],ra16=row['ra'],dec16=row['dec'],pmra=row['pmra'],pmdec=row['pmdec'],G=row['phot_g_mean_mag'],ruwe=row['ruwe'],dG=round(gd,5),dRUWE=round(rd,5),static_match=int(match),sep16=round(old,4),min_sep=round(minpos,4),closest_epoch=at,tics='|'.join(sorted(linked[gid])),other_tic_conflict='|'.join(sorted(tic_conflicts[gid]))))
        if len(matches)!=1:
            print('ambiguous',label,matches,[(i['source_id'],i['phot_g_mean_mag'],i['ruwe'])for i in z]);raise ValueError('metadata')
        hosts=[w for w in z if w['source_id']in catalog]
        assert len(hosts)==1
        r=hosts[0];gid=r['source_id'];u=next(t for t in bucket if t['dr3']==gid)
        cl='quarantine'if gid!=matches[0]else('exact'if f==gid else'binary64')
        full.append(dict(target=label,archived=f,matched_metadata=matches[0],host_dr3=gid,status=cl,gaia_interval_rows=sum(x['target']==label and x['in_interval']for x in bucket),guard_dr3='|'.join(sorted(v['source_id']for v in z)),guard_tic='|'.join(sorted(set().union(*(linked[v['source_id']]|tic_conflicts[v['source_id']]for v in z)))),guard_2mass=catalog[gid]['name_2mass'],host_G=r['phot_g_mean_mag'],archived_G=x['gmag'],sep2016=u['sep16'],min_sep=u['min_sep'],ra16=r['ra'],dec16=r['dec'],pmra=r['pmra'],pmdec=r['pmdec']))
    return dict(resolved=full,buckets=bucket,tic_map=cross)
if __name__=='__main__':
    d=state()
    print(Counter(x['status']for x in d['resolved']))
    for x in d['tic_map']:
        if x['local_conflict']or not x['linked']:print(x)
    print([(x['target'],x['guard_tic'])for x in d['resolved'] if not x['guard_tic'] or '|'in x['guard_tic']])
