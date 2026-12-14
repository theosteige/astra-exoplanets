"""Only columns that identify dates, instruments or records. Never open any velocities here."""
from jr_dates import parse_tsv,GUARDS,ENDPOINT
from nv_base import *
from pathlib import Path
import sys,time
A=Path('ohp');N=Path('neid4');LOCK=A/'time_lock.json';OUT=A/'epochs'
def selectors():
    defs=[('sophie','J/A+A/625/A17/table2','recno BJD',155,155),('hurt','J/AJ/163/218/table1','recno BJD Inst',27,27),('vis','J/A+A/643/A112/tabled3','recno BJD',321,321),('hwo','J/AJ/170/343/table5','HD recno BJD Inst BibCode',921,2499)]
    proj=[]
    for code,name,keys,lo,hi in defs:
        cols=keys.split();params={'-source':name,'-out':','.join(cols),'-out.max':str(hi+1),'-out.form':'TSV'}
        if code=='hwo':params.update(HD='95735')
        proj.append(dict(id=code,parameters=params,url=ENDPOINT,columns=cols,lo=lo,hi=hi))
    return dict(guards=GUARDS,star='GJ 411',gaia='762815470562110464',tics=['166646191','353969903'],projections=proj)
def prior():
    d=[x for x in read(N/'plan/schedule.csv.gz')if x['star']=='GJ 411']
    check={k:sum((r['inst'],r['role'])==k for r in d) for k in [('N','D'),('N','R'),('N','X'),('V','D'),('V','X')]}
    if list(check.values())!=[71,70,113,276,118]or len(d)!=648:raise ValueError('old roles')
    return d
def verify(code):
    if LOCK.is_symlink()or dig(LOCK)!=code:raise ValueError('lock')
    x=json.loads(LOCK.read_bytes())
    if x['selectors']!=selectors():raise ValueError('changed queries')
    for k,h in x['files'].items():
        f=Path(k)
        if f.is_symlink()or not f.resolve().is_relative_to(Path.cwd())or dig(f)!=h:raise ValueError('dependency '+k)
    sel=x['selectors']['projections'];old=prior()
    if len(sel)!=4 or sum(v['lo']for v in sel)!=1424:raise ValueError('query shape')
    print('PASS',len(x['files']),len(sel),sum(v['lo']for v in sel),len(old),sum(v['role']=='R'for v in old),flush=True)
    return sel
def offset(val):
    v=float(val)
    valid=[off for off in (0.,2400000.,2450000.)if 2445000.<v+off<2462000.]
    if len(valid)!=1:raise ValueError('uncertain reference')
    return valid[0]
def check(t,rows):
    if not t['lo']<=len(rows)<=t['hi'] or any(list(z)!=t['columns']for z in rows):raise ValueError('count/fields '+str(len(rows)))
    if len({int(x['recno'])for x in rows})!=len(rows):raise ValueError('record key')
    if t['id']=='hwo'and {x['HD']for x in rows}!={'95735'}:raise ValueError('HD guard')
    vals={offset(x['BJD'])for x in rows}
    if len(vals)!=1:raise ValueError('offset disagreement')
    return next(iter(vals))
def fetch(code):
    ts=verify(code)
    if any(dig(Path('..')/p)!=h for p,h in GUARDS.items()):raise ValueError('external protocol')
    OUT.mkdir(exist_ok=True)
    for t in ts:
        k=t['id'];p=OUT/(k+'.csv.gz');m=OUT/(k+'.json');err=OUT/(k+'_error.json')
        if err.exists():raise ValueError('earlier failed selection')
        if m.exists():
            z=json.loads(m.read_bytes())
            if z['lock']!=code or z['output']!=dig(p):raise ValueError('receipt')
            if z['offset']!=check(t,read(p)):raise ValueError('offset')
            continue
        if p.exists():raise ValueError('unknown prior')
        r,b=get(t['url'],t['parameters'],110)
        try:
            if r.get('status')!=200:raise RuntimeError('status '+str(r.get('status',r.get('error'))))
            rows=parse_tsv(b,t['columns']);off=check(t,rows)
        except Exception as e:
            reason=str(e)[:100]if type(e) in (ValueError,RuntimeError)else type(e).__name__
            jwrite(err,dict(r,lock=code,problem=reason));raise
        write(p,rows);jwrite(m,dict(r,lock=code,output=dig(p),n=len(rows),offset=off))
        print(k,len(rows),off,flush=True);time.sleep(2.)
if __name__=='__main__':
    if sys.argv[1]=='verify':verify(sys.argv[2])
    elif sys.argv[1]=='dates':fetch(sys.argv[2])
    else:raise ValueError('mode')
