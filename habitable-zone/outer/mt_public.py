"""Read and snapshot public target JSON and linked reports for TESS-first hosts."""
from mt_inventory import *
import prior_art
def run():
    if SL.exists():raise FileExistsError(SL)
    existing={v['tic']:v for v in getcsv('derived/exofop.csv')}
    targets=readcsv(MT/'options.csv');out=[]
    prior_art.root=MT/'metadata';prior_art.root.mkdir(parents=True,exist_ok=True)
    for r in targets:
        t=r['tic'];d=M/'metadata'/t if t in existing else prior_art.root/t
        f=d/'metadata.json'
        if not f.exists():
            if t in existing:raise FileNotFoundError(f)
            for attempt in range(3):
                try:
                    prior_art.check(int(t),r['name']or '2MASS J'+r['tm']);break
                except Exception as e:
                    print(type(e).__name__,t,flush=True);time.sleep(attempt+1)
            time.sleep(.25)
        record=json.loads(f.read_bytes());raw=(d/'exofop.json').read_bytes()
        if sha(raw)!=record['sha256']:raise ValueError('raw ExoFOP digest')
        j=json.loads(raw)
        entry={k:record[k]for k in ['tic','host','sha256','names','exofop','planet_parameters','uploaded_files','tags','reports']}
        entry.update(tois=j.get('tois',[]),ctois=j.get('ctois',[]),time_series=len(j.get('time_series',[])),companions=len(j.get('stellar_companions',[])),catalog=[v for v in getcsv('catalog_hits.csv')if v['tic']==t])
        for report in entry['reports']:
            b=Path(report['file']).read_bytes();assert sha(b)==report['sha256']
            report['content']=b.decode()
        out.append(entry)
    put(MT/'public.json.gz',gzip.compress((json.dumps(out,sort_keys=True,indent=1)+'\n').encode(),mtime=0))
    print('records',len(out),'files',sum(len(x['uploaded_files'])for x in out),'reports',sum(len(x['reports'])for x in out),flush=True)
if __name__=='__main__':run()
