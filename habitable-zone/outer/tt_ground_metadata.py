"""Metadata projection following verified remote forecast seal. No FOP file downloads."""
from tt_ground_controls import *
import sys,re
FORECAST='5a08c7b68fe70cd6affc3b64bfd9b060bbb43989c7b0abe011de4b01690cd3e9'
REMOTE='cb29855c3353d7170c069bb32b7476b78bc06bde'
def check_forecast():
    p=G/'lock.json';assert sha(p)==FORECAST
    for f,s in json.loads(p.read_bytes())['files'].items():
        if sha(f)!=s:raise ValueError(f)
def run(remote):
    check_forecast()
    assert remote==REMOTE and not (G/'second.json').exists()
    rows=[];proof={}
    for t,info in json.loads((G/'sources.json').read_bytes()).items():
        a=requests.get(info['url'],timeout=(10,70));a.raise_for_status();raw=a.content
        dig=hashlib.sha256(raw).hexdigest();assert dig==info['raw_sha256']
        proof[t]=dict(url=info['url'],raw_sha256=dig,utc=datetime.now(timezone.utc).isoformat(),remote=remote)
        d=json.loads(raw);exposures={str(r['tsobid']):r for r in d.get('time_series',[])if r.get('tsobid')}
        for x in d['files']:
            if x['ftype']not in {'Light_Curve','Photometry'}or x['fext'].lower() not in {'tbl','txt','dat','csv'}:continue
            fid=str(x['fid']);assert fid.isdigit();url='https://exofop.ipac.caltech.edu/tess/get_file.php?id='+fid
            z=exposures.get(str(x.get('fobid')),{})
            fname=str(x['fname']);flag=int(bool(re.search(r'ttv|depth|epoch|timing|early|late|no[_-]?trans|ingress|egress|detect|partial|confirm|eclips|reject|flat|offtarget|false|delay|offset|minute|[0-9]+min|245[0-9]{4}[.]|246[0-9]{4}[.]|O-C|t0[=_-]|\d\.\d{4,}',fname,re.I)))
            row=dict(tic=t,id=info['id'],url=url,potentially_unblinding=flag,fname_sha256=hashlib.sha256(fname.encode()).hexdigest(),fname=fname if not flag else '[withheld]')
            row.update({k:str(x.get(k)or'')for k in ['fid','ftype','fext','ftoi','fdate','fobid']})
            row.update({k:str(z.get(k)or'')for k in ['tstel','tscam','tsfilt','tsdate','tstoi']})
            rows.append(row)
    assert len(rows)==len({r['fid']for r in rows})
    write(G/'files.csv',rows);(G/'projected.json').write_text(json.dumps(proof,indent=2,sort_keys=True)+'\n')
    print('only metadata',len(rows),dict(Counter(r['id']for r in rows)),'withheld',sum(r['potentially_unblinding']for r in rows))
if __name__=='__main__':run(sys.argv[1])
