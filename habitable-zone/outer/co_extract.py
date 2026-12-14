"""Exact, fail-closed row projection for historical comparisons only. No ESO access."""
from co_geometry import *
BANK='rvbank2/table4'
PROJ={BANK:'recno Target BJD DRVmlcnzp e_DRVmlcnzp RVdrsnzp e_RVdrsnzp DRVmlc e_DRVmlc RVdrs e_RVdrs CRX dLW Halpha NaD1 NaD2 Flag FWHMDRS Contrast BIS SNRDRS BERV NZPmlc NZPdrs ExpTime Mask RHKp e_RHKp',
      'cls6':'recno CPS Inst ObID BJD RVel e_RVel SVal cts'}
SOURCE={BANK:('bank.csv.gz',11401,252615),'cls6':('comparison.csv.gz',954,104720)}
def authorized(code):
    p=C/'allocation.json'
    if dig(p)!=code:raise ValueError('authorization')
    seal=raw(p)
    if seal['parent']!=TIMELOCK or seal['columns']!=PROJ:raise ValueError('data roles')
    for n,h in seal['files'].items():
        f=Path(n)
        if not f.resolve().is_relative_to(Path.cwd())or dig(f)!=h:raise ValueError('untrusted file '+n)
    a,b=exposures()
    if len(a)!=12355 or len(b)!=1392:raise ValueError('time selection')
    summary={r['host']:r for r in read(C/'stellar.csv')};assert list(summary)==NAMES
    if len(set((r['source'],r['record_id'])for r in a))!=len(a):raise ValueError('duplicate record')
    if any(r['id']!='c%02d'%NAMES.index(r['target'])or r['instrument']!='HARPS'and r['target']!='HD115617'for r in a):raise ValueError('wrong identity')
    if any(int(r['prior_file'])or int(r['exact_old'])or num(r['delta'])<=.6 for r in b):raise ValueError('exposure overlap')
    return a
def verify(v,r,k):
    if int(v['recno'])!=int(r['record_id'])or str(v['Target'if k==BANK else'CPS'])!=r['alias']or abs(tdb(v['BJD'])-num(r['bjd']))>1.e-7:raise ValueError('metadata mismatch')
    if k!=BANK and (r['target']!='HD115617'or str(v['Inst'])!=r['instrument']):raise ValueError('comparison instrument')
def projectonly(code,do=False):
    a=authorized(code);summary=[]
    for k,(fname,expected,size)in SOURCE.items():
        subset={int(r['record_id']):r for r in a if r['source']==k}
        assert len(subset)==expected
        # These tables are legacy bulk catalogues. No spectrum or new archive is read.
        src=H/'data/rv'/(k+'.parquet')
        if pq.ParquetFile(src).metadata.num_rows!=size:raise ValueError('source size')
        cols=PROJ[k].split()if do else ('recno Target BJD'if k==BANK else 'recno CPS Inst ObID BJD').split()
        if not set(cols)<=set(pq.ParquetFile(src).schema.names):raise ValueError('source schema')
        tab=pq.read_table(src,columns=cols,filters=[('recno','in',sorted(subset))],use_threads=False)
        if len(tab)!=len(subset)or set(tab['recno'].to_pylist())!=set(subset):raise ValueError('selector')
        out=[]
        for v in sorted(tab.to_pylist(),key=lambda x:int(x['recno'])):
            r=subset[int(v['recno'])];verify(v,r,k)
            out.append(dict(id=r['id'],**v))
        q=dict(source=k,columns=cols,rows=len(out),targets={s:sum(r['target']==s for r in subset.values())for s in NAMES})
        if do:
            f=C/fname
            if f.exists():raise FileExistsError(f)
            write(f,out);q.update(file=fname,sha256=dig(f))
        print(k,len(out),q.get('sha256','identities only'),flush=True);summary.append(q)
    if do:jwrite(C/'extraction.json',dict(utc=now(),allocation=code,inputs=summary))
    return summary
def audit(code):
    a=authorized(code);extract=raw(C/'extraction.json')
    if extract['allocation']!=code:raise ValueError('bad seal')
    allrows=[]
    for report in extract['inputs']:
        k=report['source'];fname,count,_=SOURCE[k];f=C/fname
        if dig(f)!=report['sha256']or report['columns']!=PROJ[k].split():raise ValueError('input changed')
        sel={int(r['record_id']):r for r in a if r['source']==k}
        rows=read(f);assert len(rows)==count and set(int(x['recno'])for x in rows)==set(sel)
        for x in rows:
            r=sel[int(x['recno'])];verify(x,r,k)
            if x['id']!=r['id']:raise ValueError('wrong ID')
        allrows.append(rows)
    if [x['source']for x in extract['inputs']]!=list(SOURCE):raise ValueError('inputs')
    return allrows
if __name__=='__main__':
    import sys
    if len(sys.argv)!=3 or sys.argv[1]not in ('identities','discovery'):raise ValueError('identities|discovery SHA256')
    projectonly(sys.argv[2],sys.argv[1]=='discovery')
