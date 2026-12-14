"""Local analysis with read-only integrity checks and exact reproducibility."""
from yr_scan import *
def execute(code,second):
    q,rows=allowed(code,second)
    obs=raw(q,rows,code,second)
    sets,stats,nightly=reduced(obs)
    print('Discovery reductions',[(x['star'],x['inst'],x['nights'],x['failures'])for x in stats if x['mode']=='primary'],flush=True)
    t=scan(sets);t['nightly']=nightly;t['quality']=stats
    return t
def output(code,second):
    table=execute(code,second);OUT.mkdir(exist_ok=True)
    for name,rows in table.items():
        if not rows:continue
        f=OUT/(name+('.csv.gz'if name in ['leaveout','nightly','injections']else'.csv'))
        if f.exists():
            if read(f)!=[{k:str(x)for k,x in r.items()}for r in rows]:raise ValueError('analysis mismatch '+name)
        else:write(f,rows)
    print('PASS',sum(bool(x)for x in table.values()),len(table['controls']),len(table['screen']),sum(q['pass_all']for q in table['screen']))
if __name__=='__main__':output(*sys.argv[1:])
