"""Mode-locked timing selector. No photometry or individual quality fields requested."""
from tr_propose import *
import sys
TS=R/'time_lock.json';J='J/MNRAS/497/3790/table2'
BASE='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv'
ALLOWED='recno,Number,Name,Time'.split(',')
def requests_list():
    s=json.loads((GROUND/'fields_times.json').read_bytes())
    if s['catalogue']!=J or [r['field']for r in s['fields']][:4]!=ALLOWED:raise ValueError('time projection')
    if len(PLANNED)!=17 or set(PLANNED)&{9,13,15,16,24,26,30,31,34,35,37,40}:raise ValueError('selection')
    return [dict(number=k,url=BASE,params={'-source':J,'Number':str(k),'-out':','.join(ALLOWED),'-out.max':'234676'})for k in PLANNED]
def preflight(code):
    if len(code)!=64 or dig(TS)!=code:raise ValueError('wrong time registration')
    z=json.loads(TS.read_bytes())
    for key,expected in z['files'].items():
        p=Path(key)
        if p.is_symlink()or not p.resolve().is_relative_to(Path.cwd())or dig(p)!=expected:raise ValueError('input '+key)
    if requests_list()!=z['queries']:raise ValueError('selectors changed')
    data=classify();proposed=read(R/'scope.csv')
    if [{k:str(v)for k,v in r.items()}for r in data]!=proposed:raise ValueError('scope')
    return z['queries']
def parse(blob,k):
    lines=[x for x in blob.decode('utf8').splitlines()if x.strip()and not x.startswith('#')]
    if len(lines)<3 or lines[0].split('\t')!=ALLOWED:raise ValueError('invalid schema')
    j=next(idx for idx,row in enumerate(lines)if re.fullmatch(r'[\-\s]+',row))
    out=[];ids=set();names=set()
    for line in lines[j+1:]:
        vals=[x.strip()for x in line.split('\t')]
        if len(vals)!=4 or int(vals[1])!=k:raise ValueError('filtered key mismatch')
        rec=int(vals[0]);t=float(vals[3])
        if rec in ids or not 1<=rec<=234675:raise ValueError('invalid metadata id')
        ids.add(rec);names.add(vals[2])
        if 2450000.<=t<2461000.:offset=0
        elif 0.<=t<11000.:offset=2450000
        elif 50000.<=t<61000.:offset=2400000
        else:raise ValueError('unexpected time range')
        out.append(dict(zip(ALLOWED,vals))|{'nominal_offset':offset})
    if not 1<=len(ids)<=50000 or len(names)!=1:raise ValueError('ambiguous projection')
    return out
def download(code):
    plan=preflight(code);folder=R/'timing';folder.mkdir(exist_ok=True)
    with requests.Session()as con:
        for call in plan:
            k=call['number'];p=folder/('%02d.csv.gz'%k);receipt=folder/('%02d.json'%k)
            if receipt.exists():
                old=json.loads(receipt.read_bytes())
                if old['seal']!=code or old['selector']!=call or old.get('output')and old['output']!=dig(p):raise ValueError('receipt')
                if old.get('status')==429:break
                continue
            if p.exists():raise FileExistsError('partial access')
            info={'utc':now(),'selector':call,'seal':code,'failed':[]}
            for attempt in [1,2]:
                try:r=con.get(call['url'],params=call['params'],headers={'User-Agent':'CoolHostArchiveStudy/1.0'},timeout=(28,90),allow_redirects=False)
                except requests.RequestException as exc:
                    info['failed'].append({'utc':now(),'exception':type(exc).__name__})
                    if attempt==1:time.sleep(3.)
                    continue
                info.update(status=r.status_code,sha256=sha(r.content),nbytes=len(r.content),url=r.url)
                if r.status_code==200:
                    try:
                        data=parse(r.content,k);write(p,data);info.update(output=dig(p),n=len(data),names=list(set(v['Name']for v in data)))
                    except (ValueError,StopIteration,KeyError,UnicodeError)as err:info['parse_failure']=type(err).__name__
                break
            jwrite(receipt,info)
            print(k,info.get('status'),info.get('n'),info.get('names'),flush=True)
            if info.get('status')==429 or 'parse_failure'in info:break
            time.sleep(1.5)
if __name__=='__main__':
    if len(sys.argv)==3 and sys.argv[1]=='--request-dates':download(sys.argv[2])
    elif len(sys.argv)==2:print('Verified metadata requests',len(preflight(sys.argv[1])))
    else:raise SystemExit('Pass a registered SHA-256 to check the static selectors.')
