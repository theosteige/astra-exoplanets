"""Produce a metadata-only test roster. The TESS files are not read here."""
from me_quality import *
def retain():
    s=roster()[1];q=getcsv('derived/quality.csv.gz')
    veto={k['tic']for k in getcsv('catalog_hits.csv')if not k['source'].startswith('nasa_ps')}|{k['tic']for k in getcsv('derived/tces.csv')}
    keep=[]
    for r in q:
        if r['quality']!='1' or r['ntce']!='0':continue
        if r['tic']in veto:raise ValueError(('unrecognized previous signal',r['tic']))
        keep.append(r)
    keep.sort(key=lambda r:(int(r['tic']),-int(r['sign']),float(r['period']),float(r['epoch']),float(r['hour'])))
    assert Counter(v['sign']for v in keep)=={'1':72,'-1':94}
    return [dict(which=f'ME{i+1:03d}',**r)for i,r in enumerate(keep)]
def inventory():
    import pyarrow as pa,pyarrow.parquet as pq
    pa.set_cpu_count(1);pa.set_io_thread_count(1)
    g=retain();stars=roster()[1]
    tic={int(r['tic'])for r in g};cals={67646988,92226327,410153553}
    assert not tic&cals
    assert len(tic)==42
    site=Path(os.environ['HIST'])/'data/index'
    raw=[];origins=[]
    for k in range(1,110):
        src=site/f's{k:04d}.parquet'
        if not src.exists():raise FileNotFoundError(src)
        tab=pq.read_table(src,columns=['file','stamp','sector','tic','release'],filters=[('tic','in',sorted(tic|cals))],use_threads=False).to_pylist()
        for v in tab:
            if v['tic']in tic or v['tic']in cals:
                if int(v['sector'])!=k:raise ValueError(v)
                r=dict(**v,role='prospective'if v['tic']in tic else'retrospective')
                raw.append(r)
        origins.append(dict(sector=k,index=src.name,sha256=sha(src.read_bytes()),n=len(tab)))
    raw.sort(key=lambda v:(int(v['tic']),int(v['sector'])))
    if len(set((x['tic'],x['sector'])for x in raw))!=len(raw):raise ValueError('duplicate sector releases')
    count=Counter(x['tic']for x in raw)
    for s in stars.values():
        t=int(s['tic'])
        if t in tic and count[t]!=int(s['ntess']):raise ValueError((t,count[t],s['ntess']))
    if not cals.issubset(count):raise ValueError('control sector missing')
    nh=[]
    for a in stars.values():
        if int(a['tic'])not in tic|cals:continue
        for b in stars.values():
            if a['tic']==b['tic']:continue
            ra=np.radians(float(a['ra'])-float(b['ra']));d,e=np.radians([float(a['dec']),float(b['dec'])])
            sep=3600.*np.degrees(2.*np.arcsin(np.hypot(np.sin((d-e)/2.),(np.cos(d)*np.cos(e))**.5*np.sin(ra/2.))))
            if sep<=350.:nh.append(dict(star=a['tic'],neighbor=b['tic'],separation=sep,other_selected=int(int(b['tic'])in tic|cals)))
    write('derived/tess_neighbors.csv',nh,cols=['star','neighbor','separation','other_selected'])
    write('derived/tess_files.csv',raw);write('derived/tess_index.csv',origins)
    write('derived/hypotheses.csv.gz',g)
    print(len(g),len(tic),len(raw),{c:count[c]for c in sorted(cals)},len(nh),flush=True)
if __name__=='__main__':inventory()
