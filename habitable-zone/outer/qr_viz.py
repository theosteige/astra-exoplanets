"""VizieR entries from static precise RV solutions. No observations queried."""
from qr_nasa import *
BANNED={'TOI-1450 A','GJ 4333','LP 462-27'}
def sample():
    refs=read(Q/'refs.csv.gz')
    tiny=[r for r in refs if 0<num(r['pl_rvamperr1'])<=.55 and 0<num(r['pl_bmasse'])<=15. and r['tran_flag']=='0'and bib(r)[:4].isdigit()]
    names={r['hostname']for r in tiny}-BANNED
    records=[r for r in refs if r['hostname']in names and bib(r)[:4].isdigit()and len(bib(r))==19 and 'arXiv'not in bib(r)]
    pubs=defaultdict(set)
    for r in records:
        code=bib(r)
        if int(code[:4])>=2017:pubs[code].add(r['hostname'])
    return names,tiny,records,pubs
def sources():
    names,tiny,records,pubs=sample()
    log=Q/'viz.jsonl'
    cache={r['code']:r for r in map(json.loads,(D/'viz.jsonl').read_text().splitlines())if r.get('status')==200}
    done={r['code']for r in map(json.loads,log.read_text().splitlines())}if log.exists()else set()
    print('stars',len(names),'papers',len(pubs),'cached',len(set(cache)&set(pubs)),flush=True)
    for j,code in enumerate(sorted(pubs,key=lambda k:(-int(k[:4]),k))):
        if code in done:continue
        if code in cache:
            z=dict(cache[code],hosts=sorted(pubs[code]),origin='previous')
        else:
            d,b=get('https://vizier.cfa.harvard.edu/viz-bin/VizieR-2',{'-source':code},18)
            if d.get('status')==429:print('rate limited');break
            z=dict(d,code=code,hosts=sorted(pubs[code]),tables=table_rows(b),origin='direct')
        with log.open('a')as f:f.write(json.dumps(z,sort_keys=True)+'\n')
        print(j+1,code,len(z['hosts']),len(z['tables']),sum(x['rv']for x in z['tables']),flush=True)
        if z['origin']=='direct':time.sleep(1.25)
def summary():
    rows=[]
    for z in map(json.loads,(Q/'viz.jsonl').read_text().splitlines()):
        for k in z['hosts']:
            for t in z['tables']:
                if t['rv']:rows.append(dict(host=k,code=z['code'],**t))
    if rows:write(Q/'viz.csv',rows)
    print('entries',len(rows),'hosts',len(set(q['host']for q in rows)),'tables',len(set(q['path']for q in rows)))
if __name__=='__main__':sources();summary()
