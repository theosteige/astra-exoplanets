"""Exact catalog identifier lookup in a pinned subset of public arXiv papers.

This is a supplementary search. It cannot exclude an announcement in an
omitted paper, a linked table, an image, or a differently formatted name.
Retain bibliographic matches only, without redistributing paper text.
"""
from pathlib import Path
import requests,sys,re,io,json,hashlib,time,datetime,collections
import pyarrow.parquet as pq
import sqlite3

REV='64afbfa92b18789ab91e5f6cb84543202187d49a'
PROJECT='ragarwal/arxiv-markdown'
API=f'https://huggingface.co/api/datasets/{PROJECT}/tree/{REV}/astro-ph?recursive=true'
URL=f'https://huggingface.co/datasets/{PROJECT}/resolve/{REV}/'
ROOT=Path(__file__).resolve().parents[1]
CACHE=Path('refs/papers')
INDEX=CACHE/(REV+'.sqlite3')
PAT=re.compile(r'(?<![0-9])(?:[0-9]{8}[+-][0-9]{7}|[0-9]{6,20})(?![0-9])')
def digest(s):return hashlib.sha256(s.encode()).digest()[:16]
def utc():return datetime.datetime.now(datetime.timezone.utc).isoformat()
def get(url):
    for attempt in range(3):
        try:
            r=requests.get(url,timeout=(10,110))
            if r.status_code==429:raise RuntimeError('rate limit')
            if r.status_code//100!=2:raise OSError('HTTP '+str(r.status_code))
            return r.content
        except (requests.RequestException,OSError):
            if attempt==2:raise
            time.sleep(5+attempt*10)
def open_index():
    CACHE.mkdir(exist_ok=True,parents=True)
    q=sqlite3.connect(INDEX)
    q.executescript('''
      CREATE TABLE IF NOT EXISTS hits(hash BLOB, identifier TEXT);
      CREATE TABLE IF NOT EXISTS bib(identifier TEXT PRIMARY KEY, name TEXT, day TEXT);
      CREATE TABLE IF NOT EXISTS provenance(file TEXT PRIMARY KEY, sha TEXT, bytes INTEGER, n INTEGER, np INTEGER, ntext INTEGER);
    ''')
    return q
def records(data):
    f=pq.ParquetFile(io.BytesIO(data))
    for frame in f.iter_batches(batch_size=50,columns=['arxiv_id','published','title','abstract','categories','text'],use_threads=False):
        for a in frame.to_pylist():
            t='\n'.join(str(a[k] or '')for k in ('title','abstract','text'))
            # Common LaTeX formatting in catalog numbers.
            t=t.translate(str.maketrans({'−':'-','–':'-','＋':'+','\u00a0':' ','\u200b':None}))
            t=re.sub(r'(?<=[0-9])(?:\s*\$?\{?([+-])\}?\$?\s*)(?=[0-9]{7}(?!\d))',r'\1',t)
            yield a,set(PAT.findall(t))
def build(year=1996):
    q=open_index(); manifest=json.loads(get(API))
    todo=sorted([x for x in manifest if x['path'].endswith('.parquet')and int(x['path'].split('/')[1])>=year],key=lambda x:x['path'],reverse=True)
    for x in todo:
        path=x['path'];expected=x['lfs']['oid']
        done=q.execute('select sha from provenance where file=?',(path,)).fetchone()
        if done:
            assert done[0]==expected
            continue
        local=CACHE/'astro2024.parquet'
        data=local.read_bytes() if path=='astro-ph/2024/part-0000.parquet'and local.is_file()else get(URL+path)
        assert len(data)==x['size'] and hashlib.sha256(data).hexdigest()==expected
        n=neb=ntext=0
        with q:
            for a,terms in records(data):
                n+=1;neb+=int('astro-ph.EP'in str(a['categories']));ntext+=int(bool(a['text']))
                key=str(a['arxiv_id'])
                q.execute('insert or ignore into bib values(?,?,?)',(key,str(a['title']),str(a['published'])))
                q.executemany('insert into hits values(?,?)',[(digest(v),key) for v in terms])
            q.execute('insert into provenance values(?,?,?,?,?,?)',(path,expected,len(data),n,neb,ntext))
        del data
        print(path,n,neb,ntext,flush=True)
    q.execute('CREATE INDEX IF NOT EXISTS token ON hits(hash)')
    q.commit()
    print('index',q.execute('select count(*) from hits').fetchone(),flush=True)
def names():
    yield 'control-k218',['201912552']
    yield 'control-toi700',['150428135']
    yield 'control-trappist1',['246199087','23062928-0502285']
    yield 'control-kepler186',['8120608']
    yield 'epic211904757',['211904757','175264879','660995883467817472','08403514+1847490']
    yield 'epic212609826',['212609826','178927572','3623596635563322112','13184159-1022026']
    for n in range(10,14):
        j=json.loads((ROOT/f'reports/mixed{n}/targets.json').read_bytes())
        for tic,aliases in j.items():
            a={tic}
            for alias in aliases:
                if alias.startswith(('2MASS','Gaia','EPIC','KIC')):a.update(PAT.findall(alias))
            yield f'mix{n}tic{tic}',sorted(a)
    for epic in ['211894013','211597295','212694315','211423671','211908826','211934092','211642289','220166618','211950843','211949497','212456147','212552611']:
        p=ROOT/f'reports/epic{epic}/public_repositories.json'
        if p.is_file():
            a=json.loads(p.read_bytes())['terms']
            yield f'epic{epic}',[v for v in a if PAT.fullmatch(v)]
def report(p):
    q=open_index();q.row_factory=sqlite3.Row
    files=[dict(a) for a in q.execute('select * from provenance order by file')]
    assert sum(r['n']for r in files)>0
    matches={}
    for label,terms in names():
        matches[label]={}
        for v in terms:
            rows=q.execute('select distinct bib.identifier, name, day from hits join bib using(identifier) where hash=? order by day, bib.identifier',(digest(v),)).fetchall()
            matches[label][v]=[dict(r)for r in rows]
            if rows:print(label,v,len(rows),rows[0]['name'][:63])
    result=dict(date=utc(),project=PROJECT,revision=REV,base=URL,files=files,papers=sum(r['n']for r in files),
        with_text=sum(r['ntext'] for r in files),ep=sum(r['np']for r in files),matches=matches,
        limitations='Subset only. Exact numeric IDs may match measurements. Results require manual verification. Text extraction can break identifiers.')
    print(result['papers'],result['ep'])
    Path(p).write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':
    if sys.argv[1]=='build':build(int(sys.argv[2]) if len(sys.argv)>2 else 1996)
    elif sys.argv[1]=='report':report(sys.argv[2])

