"""Match static NASA citations to VizieR descriptions only, via the Harvard mirror."""
from nv_base import *
from urllib.parse import unquote
from html import unescape
def bib(r):
    m=re.search(r'/abs/([^/]+)/',r['pl_refname'])
    return unquote(m.group(1))if m else ''
def table_rows(b):
    text=re.sub(r'<[^>]*>', ' ',b.decode(errors='replace'))
    lines=[' '.join(unescape(z).split())for z in text.splitlines()]
    out=[]
    for line in lines:
        m=re.search(r'(J/[^ ]+)\s+(.+?)\s*\(([0-9, ]+) rows?\)',line)
        if not m:continue
        path,desc,count=m.groups();count=int(re.sub(r'\D','',count))
        if any(r['path']==path for r in out):continue
        rv=bool(re.search(r'velocit|\bRVs?\b|\bvrad\b|HARPS|MAROON|HIRES|ESPRESSO|CARMENES|NEID|HPF|NIRPS|SPIRou|Doppler',desc+' '+path,re.I))
        out.append(dict(path=path,description=desc[:390],n=count,rv=int(rv)))
    return out
def getrefs():
    refs=read(D/'rv_refs.csv.gz');good=defaultdict(set);small=set()
    for r in refs:
        k=r['hostname']
        if 0<num(r['pl_bmasse'])<=15 and num(r['pl_rvamperr1'])<=1.25 and num(r['pl_rvamp'])>0:small.add(k)
    for r in refs:
        code=bib(r)
        if len(code)!=19 or 'arXiv'in code:continue
        if r['hostname'] in small:good[code].add(r['hostname'])
    req=sorted(good,key=lambda x:(min(0 if num(r['st_teff'])<3900 else 1 for r in refs if bib(r)==x),-int(x[:4]),x))
    print('plan',len(req),'bibcodes',len(small),'hosts',flush=True)
    log=D/'viz.jsonl';seen={z['code']for z in map(json.loads,log.read_text().splitlines())if z.get('status')==200}if log.exists()else set()
    for j,code in enumerate(req):
        if code in seen:continue
        d,b=get('https://vizier.cfa.harvard.edu/viz-bin/VizieR-2',{'-source':code},18)
        if d.get('status')==429:print('rate limit');break
        hits=table_rows(b)
        with open(log,'a')as f:f.write(json.dumps(dict(d,code=code,hosts=sorted(good[code]),tables=hits),sort_keys=True)+'\n')
        print(j+1,code,d.get('status',d.get('error')),len(hits),sum(x['rv']for x in hits),flush=True)
        time.sleep(1.2)
def summary():
    rows=[];entries={}
    for z in map(json.loads,(D/'viz.jsonl').read_text().splitlines()):entries[z['code']]=z
    for z in entries.values():
        for k in z['hosts']:
            for t in z['tables']:
                if t['rv']:rows.append(dict(host=k,code=z['code'],**t))
    if rows:write(D/'viz.csv',rows)
    print('inventory',len(entries),'refs',len(rows),'rv rows',len({x['host']for x in rows}),'hosts')
if __name__=='__main__':getrefs();summary()
