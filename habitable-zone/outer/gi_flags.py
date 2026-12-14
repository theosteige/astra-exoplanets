"""Static Villanova EB classifications. Preserve only flags, never open the light curves."""
from gi_eb import *
if __name__=='__main__':
    f=G/'binary.json';d=json.loads(f.read_bytes());p=G/'flags.json';assert not p.exists()
    out={}
    for t,q in d.items():
        if not t.isdigit() or not q.get('match'):continue
        r=requests.get(q['uri'],timeout=(5,30));r.raise_for_status()
        c=next(x for x in r.text.split('<tr>')if re.search('href="0*'+t+'"',x))
        text=c.split('</tr>')[0]
        out[t]=dict(sha256=hashlib.sha256(r.content).hexdigest(),uri=q['uri'],flags=re.findall(r'tooltiptext">([^<]+)</span>',text))
        print(t,out[t]['flags'],flush=True)
        time.sleep(.35)
    p.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
