"""Batch mixed-sector forecasts with an automatically selected brightening control."""
import shutil,math,traceback
from mix_blind import *
def prep(name):
    src=REPORT/name
    tasks=json.loads((src/'targets.json').read_bytes())
    fits=pd.read_csv(src/'morphology.csv')
    for ti,names in tasks.items():
        tic=int(ti)
        root=REPORT/f'tic{tic}'
        assert not (CACHE/ti).exists()
        if (root/'seal.json').exists():
            check(tic)
            continue
        r,X,z=discovery(tic)
        rows=fits[fits.tic==tic].copy()
        v=z[(z.sign<0)&(z.kind=='multi')&(z['rank']==1)]
        if not len(v):v=z[z.sign<0].sort_values(['score','rank'],ascending=[False,True]).head(1)
        assert len(v)==1
        neg=v.iloc[0]
        home=root/ti;home.mkdir(parents=True,exist_ok=True)
        for f in (src/ti/'dim').iterdir():
            q=home/'dim'/f.name;q.parent.mkdir(exist_ok=True,parents=True)
            if q.exists():assert sha(f)==sha(q)
            else:shutil.copyfile(f,q)
        extra=characterize(tic,-1,int(neg['rank']),neg.kind,root,'bright',False)
        assert len(extra)==1
        a=pd.concat([rows[rows.label=='dim'],pd.DataFrame(extra)],ignore_index=True)
        a.to_csv(root/'morphology.csv',index=False)
        forecast(tic,['dim','bright'])
def seal(name):
    src=REPORT/name
    t=json.loads((src/'targets.json').read_bytes())
    files=[src/s for s in ('targets.json','morphology.csv','catalogue_check.json','public_repositories.json','method.md')]
    files.append(Path(__file__).resolve())
    for ti in t:
        p=ROOT/'provenance/scix'/f'tic{ti}.json'
        files.append(p)
    for ti in t:
        a,h,d=check(int(ti))
        assert not(CACHE/ti).exists()
        files.extend([d/'seal.json',d/'seal.sha256'])
        assert [p['sign']for p in a['predictions']]==[1,-1]
    out=src/'series.json'
    assert not out.exists()
    dump(out,dict(utc=stamp(),trials=len(t),files={str(f.relative_to(ROOT)):sha(f)for f in files}))
    out.with_suffix('.sha256').write_text(sha(out)+'  series.json\n')
    print(name,sha(out),len(t))
def verify(name):
    p=REPORT/name/'series.json'
    x=json.loads(p.read_bytes())
    assert sha(p)==p.with_suffix('.sha256').read_text().split()[0]
    for f,h in x['files'].items():assert sha(ROOT/f)==h,f
    t=json.loads((p.parent/'targets.json').read_bytes())
    for ti in t:
        a,h,d=check(int(ti));assert x['utc']>=a['utc']
    return t
def run(name):
    t=verify(name)
    for ti in t:
        test=REPORT/f'tic{ti}'/'test'
        if (test/'posterior.json').is_file():continue
        try:evaluate(int(ti))
        except Exception:traceback.print_exc()
def summary(name):
    t=verify(name);rows=[]
    epoch=json.loads((REPORT/name/'series.json').read_bytes())['utc']
    for ti in t:
        plan,h,d=check(int(ti));m=d/'test'
        inp=json.loads((m/'inputs.json').read_bytes())
        assert all((x['lock']==h and x['utc']>epoch)for x in inp)
        q=pd.read_csv(m/'results.csv')
        assert list(q.tag)==['dim','bright']
        q['nres']=len(inp);q['missing']=sum(bool(x.get('missing'))for x in inp)
        rows.append(q)
    out=pd.concat(rows,ignore_index=True)
    out.to_csv(REPORT/name/'scores.csv',index=False)
    print(out.reindex(columns='tic tag adjusted_z p_z p_n p_marginal passes'.split()).round(3).to_string(index=False))
if __name__=='__main__':
    {'prep':prep,'seal':seal,'check':verify,'run':run,'summary':summary}[sys.argv[1]](sys.argv[2])
