"""Photometry-free sensitivity census of longer-period transit hosts."""
from tx_rank import *
import pyarrow.parquet as pq
import pyarrow.compute as pc
from scipy.spatial import cKDTree
from tt_public import project
G=Path('giant')
def positions(vals):
    x,y=np.deg2rad(np.array(vals,dtype=float)).T
    return np.vstack((np.cos(x)*np.cos(y),np.sin(x)*np.cos(y),np.sin(y))).T
def guard(stars):
    sources,digests=prior_guards()
    groups=['../k2/design/'+f+'sample.csv'for f in ['','latek/','external/','nearby/','blocked/','precision/']]
    for p in groups+['kbridge/eligible.csv','cheops/hosts.csv','mearth/stars.csv.gz','target_list.csv','late/stars.csv']:
        h=read(p) if not p.endswith('.gz') else gzrows(p)
        for q in h:sources.append((p,q.get('tic',q.get('tid')),num(q['ra']),num(q['dec'])))
        digests[p]=sha(p)
    sources=[q for q in sources if math.isfinite(q[2]+q[3])]
    prior={t for _,t,x,y in sources}
    ref=positions([(x,y)for _,t,x,y in sources]);idx=cKDTree(ref)
    pts=positions([(q['ra'],q['dec'])for q in stars])
    sep,n=idx.query(pts);miss=[]
    for i,q in enumerate(stars):
        q.update(nearby=sources[n[i]][0],source_near=sources[n[i]][1],darc=round(2.*np.rad2deg(math.asin(sep[i]/2.))*3600.,3),prior=int(q['tic']in prior))
        if q['tic']in prior or q['darc']<=300.:miss.append(q)
    return miss,digests
def hosts():
    src=H/'results/host_inventory.csv';cat=read(src)
    old=set(z['tic'] for z in read('target_list.csv')+read('late/stars.csv'))
    stars={}
    for r in cat:
        tid=r['tic'];R,T,M,tm,n=[num(r[k])for k in ['rad','teff','mass','tmag','n']]
        if not (2400.<T<5600. and .075<R<.99 and n>=3. and tm<15.5 and math.isfinite(num(r['ra'])+num(r['dec']))):continue
        if tid in old or r['hostname'].lower().startswith(('kepler','koi-','k2-','epic')):continue
        if not .07<M<1.25:M=R
        x=T-5780.
        pin,pout=[365.2568983*(R*R*(T/5772.)**4/np.polyval(c,x))**.75/math.sqrt(M)for c in [(-3.097e-15,-1.332e-11,2.533e-8,2.136e-4,1.776),(-5.011e-16,-2.874e-12,1.526e-9,5.547e-5,.320)]]
        stars[tid]=dict(tic=tid,ra=r['ra'],dec=r['dec'],teff=T,rad=R,mass=M,tmag=tm,tau=.07560*R*M**(-1./3.),pin=pin,pout=pout)
    cat=catalogs(stars)
    chosen=[]
    for t,r in stars.items():
        for q in cat[t]:
            p,d=q['period'],q['depth_ppm']
            if 1200.<=d<135000. and p>3. and p*5.2>r['pin'] and p/3.<r['pout']:chosen.append(dict(**r,**{k:v for k,v in q.items()if k!='tic'}))
    seen,hashes=guard(chosen)
    tic={int(q['tic'])for q in chosen};vis=defaultdict(list)
    for p in sorted((H/'data/index').glob('s[0-9][0-9][0-9][0-9].parquet')):
        a=pq.read_table(p,columns=['tic','file','sector'],use_threads=False)
        for q in a.filter(pc.is_in(a['tic'],value_set=__import__('pyarrow').array(sorted(tic)))).to_pylist():vis[str(q['tic'])].append(q)
    used=set(x['tic']for p in ['search_cohorts.csv','search_cohorts_5336.csv']for x in read(H/'results'/p))
    for q in chosen:
        t=q['tic'];f=vis[t];q['nsector']=len(f)
        p,b,h,d=q['period'],q['epoch_bjd'],q['hours'],q['depth_ppm']
        epochs=set();starts=[]
        for x in f:
            start=dt.datetime.strptime(x['file'][4:17],'%Y%j%H%M%S').replace(tzinfo=dt.timezone.utc).timestamp()/86400.+2440587.5;starts.append(start)
            for n in range(math.ceil((start+.50-b)/p),math.floor((start+26.-b)/p)+1):epochs.add(n)
        q['epochs']=len(epochs);q['base']=max(starts)-min(starts)if len(starts)>1 else 0.
        q['snr']=round(math.sqrt(30.*h)*d/max(350.,900.*10**(.225*(q['tmag']-10.))),2)
        q['ratio']=round(q['pin']/p,3)
        q['cache']=int((H/'data/lc'/t).is_dir()or (H/'data/sparse'/t).is_dir()or t in used)
        q['interest']=int(q['snr']>8. and len(epochs)>=5 and q['base']>120. and q['darc']>300. and not q['prior'])
    chosen.sort(key=lambda r:(-r['interest'],r['ratio']))
    write(G/'census.csv',chosen)
    write(G/'visits.csv',[x for t,fs in vis.items()for x in fs])
    (G/'guards.json').write_text(json.dumps(hashes,indent=2,sort_keys=True)+'\n')
    print('superset',len(stars),'tested',len(chosen),'nearby',len(seen),'usable',sum(r['interest']for r in chosen))
    for x in chosen[:35]:print(x['name'],x['tic'],round(x['period'],1),x['ratio'],x['epochs'],x['snr'],round(x['base']),x['cache'],round(x['darc']))
if __name__=='__main__':hosts()
