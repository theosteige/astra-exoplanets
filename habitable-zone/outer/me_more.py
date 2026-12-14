"""Metadata opportunity assessment outside the 42 no-TCE test stars.
No flux reads outside the original MEarth discovery allocation.
"""
from me_refine import *
from me_filter import ephemerides
import datetime as dt
def nominal(t):
    return dt.datetime.strptime(str(t),'%Y%j%H%M%S').replace(tzinfo=dt.timezone.utc).timestamp()/86400.+2440587.5
def proposed():
    import pyarrow as pa,pyarrow.parquet as pq
    pa.set_cpu_count(1);pa.set_io_thread_count(1)
    holdout=getcsv('derived/forecast.csv')
    blocked={x['tic']for x in holdout}
    for a in getcsv('component_pairs.csv'):
        if a['first']in blocked:blocked.add(a['second'])
        if a['second']in blocked:blocked.add(a['first'])
    selected=[q for q in getcsv('derived/quality.csv.gz')if q['quality']=='1'and q['tic']not in blocked]
    stars=roster()[1];d={q['tic']:stars[q['tm']]for q in selected}
    root=Path(os.environ['HIST'])
    sys.path.insert(0,str(root/'.deps'))
    import tess_stars2px as t2p
    ns,rs=list(d),list(d.values())
    a=t2p.tess_stars2px_function_entry(np.array([int(t)for t in ns]),np.array([float(r['ra'])for r in rs]),np.array([float(r['dec'])for r in rs]))
    geometry={(str(int(t)),int(s)):(int(cm),int(cd),float(x),float(y))for t,s,cm,cd,x,y in zip(a[0],a[3],a[4],a[5],a[6],a[7])if 1<=s<=109}
    two={};times={}
    for k in range(1,110):
        src=root/'data/index'/f's{k:04d}.parquet'
        tab=pq.read_table(src,columns=['file','stamp','sector','tic','release'],filters=[('tic','in',[int(t)for t in ns])],use_threads=False)
        for r in tab.to_pylist():two[(str(r['tic']),k)]=r['file']
        tm=next(pq.ParquetFile(src).iter_batches(batch_size=1,columns=['stamp'],use_threads=False)).to_pylist()[0]['stamp']
        times[k]=nominal(tm)
    plans=[];slots=defaultdict(list)
    for key in sorted(set(geometry)|set(two)):
        t,s=key;cm,cd,x,y=geometry.get(key,('','','',''))
        z=dict(tic=t,sector=s,method='2min'if key in two else'ffi',file=two.get(key,''),cam=cm,ccd=cd,x=x,y=y,rough_bjd=times[s])
        plans.append(z);slots[t].append(z)
    write('extra/inventory.csv',plans)
    out=[]
    for t in ns:
        if not slots[t]:continue
        tm=d[t]['tm'];z=stack(tm);mods=[component(z,j)for j in [False,True]]
        for row in selected:
            if row['tic']!=t:continue
            r=fit(tm,mods,dict(which=f"EX{len(out)+1:03d}",**row))
            checks=Counter()
            for u in slots[t]:
                e=ephemerides(r,dict(start_bjd=u['rough_bjd'],end_bjd=u['rough_bjd']+26.),0.)
                checks[u['method']]+=sum(sg<=.7*r['hour']for i,tc,sg,nb in e)
            tces=[float(x['period'])for x in getcsv('derived/tces.csv')if x['tic']==t]
            close=0
            if tces:
                close=int(min(abs(r['period']*j/q/i-1.)for q in tces for j in range(1,7)for i in range(1,7))<.003)
            out.append(dict(**r,nsec=len(slots[t]),n2=checks['2min'],nffi=checks['ffi'],ntce=len(tces),public_harmonic=close))
    write('extra/nominal.csv',out)
    for f in [True,False]:
        g=[x for x in out if bool(x['ntce'])==f]
        print('TCE',f,'all',len(g),len(set(x['tic']for x in g)))
        for sign in [1,-1]:
            z=[x for x in g if x['sign']==sign and x['n2']+x['nffi']>=2 and not x['public_harmonic']]
            print(sign,len(z),len(set(x['tic']for x in z)),Counter((x['tic'],x['n2']>=2)for x in z))
if __name__=='__main__':proposed()
