"""Community-ephemeris clocks outside the formal timing survey, metadata only."""
from tx_rank import *
from gi_meta import positions
from scipy.spatial import cKDTree
from tt_public import project
T=Path('community')
def without_overlap(initial,stars):
    sources,digests=prior_guards()
    others=['../k2/design/'+k+'sample.csv'for k in ['','external/','blocked/','nearby/','latek/','precision/']]
    others+=['../ttv/sample.csv','kbridge/eligible.csv','cheops/hosts.csv','mearth/stars.csv.gz','giant/stars.csv','ttv/stars.csv','tx/stars.csv']
    for p in others:
        a=gzrows(p)if p.endswith('.gz')else read(p)
        for q in a:sources.append((p,q.get('tic')or q.get('tid')or '',num(q['ra']),num(q['dec'])))
        digests[p]=sha(p)
    m=Path('../diagnostics/m9ids.txt');digests[str(m)]=sha(m)
    specials=set(m.read_text().split())
    assert specials<={q[1]for q in sources}and len(specials)>=35
    for k,v in stars.items():sources.append(('original',k,num(v['ra']),num(v['dec'])))
    sources=[q for q in sources if math.isfinite(q[2]+q[3])]
    key={t for source,t,x,y in sources if source!='original'}
    area=cKDTree(positions([(x,y)for p,t,x,y in sources]))
    df=positions([(z['ra'],z['dec'])for z in initial.values()]);ds,ix=area.query(df,k=3)
    kept={};drop=[]
    for i,(t,z) in enumerate(initial.items()):
        u=next(j for j,k in enumerate(ix[i])if sources[k][:2]!=('original',t))
        p,k,x,y=sources[ix[i,u]];sep=np.rad2deg(2.*np.arcsin(ds[i,u]/2.))*3600.
        z.update(nearest_reference=p,neighbor=k,sep_arcsec=sep,direct=int(t in key))
        if sep>300. and t not in key:kept[t]=z
        else:drop.append(z)
    write(T/'overlap.csv',drop)
    return kept,digests
def sources(stars,hashes):
    cto=H/'ref/exo_ctoi.dat';by={x['CTOI']:x for x in read(cto)};hashes['ref/'+cto.name]=sha(cto)
    aux={}
    for label,z,tk,pk,dk in [('raven','raven_nsfp09_table.csv.dat','ticid','bls_per','bls_depth'),('raven_vet','raven_vet_table.csv.dat','ticid','bls_per','bls_depth'),('eumemic','eumemic_candidates_allsky.csv','TIC','P_d','depth_ppm')]:
        file=H/'ref'/z;hashes['ref/'+z]=sha(file)
        for q in read(file):
            if q[tk]in stars:aux[q[tk],label,round(num(q[pk]),4)]=num(q[dk])
    out=defaultdict(list)
    for r in read('catalog.csv'):
        t=r['tic'];label=r['source'];p,e,h=[num(r[k])for k in ['p','e','width']]
        if t not in stars or not .3<p<165. or not -1.e4<e<5000.:continue
        z=stars[t];rp=num(z['rp']);R=num(z['rad']);raw=num('');note=''
        if label=='ctoi':
            a=by.get(r['name'],{})
            if not a or a.get('User Disposition')in ['FP','FA']:continue
            if a.get('TFOPWG Disposition')in ['FP','FA']:continue
            raw=num(a['Depth ppm']);r0=num(a['Planet Radius (R_Earth)'])
            if .1<r0<50.:rp=r0
            note=a.get('Notes','')[:170].replace('\n',' ').replace('\r',' ')
        else:raw=aux.get((t,label,round(p,4)),np.nan)
        if any(abs(q['period']/p-1)<.003 for q in out[t]):continue
        if label not in ['ctoi','eumemic','raven','raven_vet']:continue
        guess=(rp/(109.076*R))**2*1.e6
        if 60.<=raw<150000.:d=raw;reason='catalog'
        elif .00005<raw<.065 and .17<raw*1.e6/guess<5.:d=raw*1.e6;reason='inferred_fraction'
        elif 60.<=guess<150000.:d=guess;reason='radius_proxy'
        else:continue
        geom=.82*float(z['tau'])*24.*p**(1./3.);given=h
        if not max(.25,.4*geom)<h<min(11.,2.2*geom):h=geom
        out[t].append(dict(tic=t,name=('CTOI-'+r['name'])if label=='ctoi'else(label+' '+t+' '+str(round(p,5))),disp=label,period=p,epoch_bjd=e+2457000.,depth_ppm=d,hours=h,radius=rp,reported_hours=given,reported_depth=raw,depth_basis=reason,claims=note))
    return out
def run():
    if (T/'allocation.json').is_file():raise FileExistsError
    stars={r['tic']:r for r in read('target_list.csv')+read('late/stars.csv')}
    init={k:v for k,v in stars.items()if v['source']in ('ctoi','raven','raven_vet','eumemic')}
    rest,hashes=without_overlap(init,stars)
    for p in ['target_list.csv','late/stars.csv','catalog.csv','split.csv','late/downloads.csv','deeper/downloads.csv','kbridge/tess.csv']:hashes[p]=sha(p)
    by=opened(rest);cat=sources(rest,hashes);rank=[]
    for t,s in rest.items():
        visits=by[t]
        if len(visits)<2:continue
        for r in cat[t]:
            p,b,h,d=[r[k]for k in ['period','epoch_bjd','hours','depth_ppm']]
            a=num(s['p_in'])/p;z=num(s['p_out'])/p
            if a>5.25 or z<.19:continue
            epochs=set();when=[];zs=[]
            for q in visits:
                st=q['start']
                for n in range(math.ceil((st+.28-b)/p),math.floor((st+26.5-b)/p)+1):
                    if n in epochs:continue
                    epochs.add(n);when.append(b+n*p)
                    zs.append(d*math.sqrt(h*30.)/q['sigma_ppm'])
            if not zs:continue
            n=len(epochs);sn=np.median(zs);base=max(when)-min(when)
            use=base>75. and ((n>=5 and sn>3.)or(n>=3 and sn>7.)or(n>=7 and sn>2.5))
            rank.append(dict(**r,nsector=len(visits),n=n,span=base,snr=sn,pin=float(s['p_in']),pout=float(s['p_out']),ratio=a,use=int(use)))
    rank.sort(key=lambda x:(-x['use'],x['ratio']));write(T/'rank.csv',rank)
    prime=[r for r in rank if r['use']];keys=sorted({q['tic']for q in prime},key=int)
    qs=[rest[k]for k in keys];write(T/'stars.csv',qs)
    obs=sorted([r for t in keys for r in by[t]],key=lambda x:(int(x['tic']),int(x['sector'])))
    write(T/'visits.csv.gz',obs)
    prim={(v['tic'],v['name'])for v in prime}
    objects=[q for t in keys for q in cat[t]]
    for i,r in enumerate(objects):
        yy=(r['tic'],r['name'])in prim
        r.update(id=f'CM{i:03}',primary=int(yy),status='explore'if yy else'context')
    write(T/'objects.csv',objects)
    (T/'guards.json').write_text(json.dumps(hashes,indent=2,sort_keys=True)+'\n')
    print('init',len(init),'clear',len(rest),'possible',len(rank),'primary',len(prime),'stars',len(qs),'visits',len(obs),'clocks',len(objects))
    for x in prime:print(x['name'],round(x['period'],3),x['n'],round(x['span']),round(x['snr'],2),round(x['ratio'],2),round(x['depth_ppm']),x['depth_basis'])
if __name__=='__main__':run()
