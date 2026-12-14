"""Read only the signed discovery series and reproduce all trial results."""
from nd_scan import *
def execute(code,second):
    data=raw(code,second);sets,stats,nightly=reduced(data)
    print('D',[(x['star'],x['inst'],x['nights'],x['failures'])for x in stats if x['mode']=='primary'],flush=True)
    t=scan(sets);t['nightly']=nightly;t['quality']=stats
    return t
def name(k):
    return OUT/(k+('.csv.gz'if k in ('leaveout','nightly','injections','aliases')else'.csv'))
if __name__=='__main__':
    table=execute(*sys.argv[1:])
    OUT.mkdir(exist_ok=True)
    for k,rows in table.items():
        if not rows:continue
        f=name(k)
        if f.exists():
            if read(f)!=[{k:str(x)for k,x in r.items()}for r in rows]:raise ValueError('mismatch '+k)
        else:write(f,rows)
    print('PASS',sum(bool(x)for x in table.values()),len(table['controls']),len(table['screen']),sum(q['pass_all']for q in table['screen']))
