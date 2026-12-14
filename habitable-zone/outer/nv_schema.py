"""Request VizieR catalogue descriptors, never table query rows."""
from nv_viz import *
def columns(path):
    d,b=get('https://vizier.cfa.harvard.edu/viz-bin/VizieR-3',{'-source':path})
    out=[]
    for s in re.findall(r'<TR>.*?</TR>',b.decode(errors='replace'),re.S|re.I):
        q=re.search(r"""name=['"]-out['"].*?value=["']([^"']+)""",s,flags=re.I)
        if not q:continue
        desc=' '.join(unescape(re.sub(r'<[^>]*>',' ',s)).split())
        if 'time.epoch'not in desc and 'stat.error' not in desc:
            desc=re.sub(r'\[[^\]]*\]','',desc)
        out.append(dict(field=q.group(1),meaning=desc[:235]))
    return dict(d,path=path,fields=out)
def selected():
    guard={r['hostname']:r for r in read(D/'guard_priority.csv')}
    seen=set()
    for entry in map(json.loads,(D/'viz.jsonl').read_text().splitlines()):
        for row in entry['tables']:
            if row['path']in seen or not row['rv']or row['n']<35:continue
            if row['path'].startswith(('J/ApJS/272/32','J/AJ/169/235','J/ApJS/255/8','J/AJ/166/153')):continue
            if not any(not(guard[k]['k2']or guard[k]['search'])for k in entry['hosts']):continue
            seen.add(row['path']);yield row['path']
def run():
    p=D/'schema.jsonl';done={q['path']for q in map(json.loads,p.read_text().splitlines())if q['fields']} if p.exists()else set()
    for path in selected():
        if path in done:continue
        z=columns(path)
        if z.get('status')==429:print('rate limit');break
        with open(p,'a')as f:f.write(json.dumps(z,sort_keys=True)+'\n')
        print(path,len(z['fields']),[q['field']for q in z['fields']][:12],flush=True)
        time.sleep(1.6)
if __name__=='__main__':run()
