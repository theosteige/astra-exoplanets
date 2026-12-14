"""Raw public ExoFOP target metadata, excluding any file or observation access."""
from tt_roster import *
from datetime import datetime,timezone
import requests,time,re
def project(t):
    # Summarize published claims and tags. No attempt to read file contents.
    q=f'https://exofop.ipac.caltech.edu/tess/target.php?id={t}&json';now=datetime.now(timezone.utc).isoformat()
    choices=[Path(f'{d}/{t}/exofop.json')for d in ['prior_art','kbridge/records','mearth/metadata','mt/metadata','late/records','cheops/records']]
    local=next((p for p in choices if p.is_file()),None)
    if local:b=local.read_bytes()
    else:
        r=requests.get(q,timeout=(6,30),headers={'User-Agent':'CoolHostArchiveStudy/1.0'});r.raise_for_status();b=r.content
    data=json.loads(b);assert 'basic_info'in data
    strings=[];per=[]
    for x in data.get('planet_parameters',[]):
        if x.get('per'):per.append({k:x[k]for k in ['name','toi','per','per_e']if x.get(k)})
    for k,v in data.items():
        if not isinstance(v,list):continue
        for row in v:
            if not isinstance(row,dict):continue
            for name,val in row.items():
                if re.search('tag|notes?|comment|fdesc',name,re.I)and val:strings.append(str(val))
    flags={s:sum(bool(re.search(s,x,re.I))for x in strings)for s in ['TTV','transit tim','variat','companion','eclips','binary','nearby','\u006eon-transit']}
    return dict(tic=t,host=data['basic_info'].get('star_names',''),source='previous'if local else 'direct',requested=now,url=q,raw_sha256=hashlib.sha256(b).hexdigest(),planet_parameters=per,files=len(data.get('files',[])),tois=len(data.get('tois',[])),ctois=len(data.get('ctois',[])),notes=len(strings),flags=flags)
def run():
    if (V/'lock.json').exists():raise FileExistsError('frozen')
    f=V/'fop.json.gz'
    rows=json.loads(gzip.decompress(f.read_bytes()))if f.exists()else []
    known={q['tic']for q in rows}
    for r in read(V/'stars.csv'):
        t=r['tic']
        if t in known:continue
        try:d=project(t)
        except Exception as e:print('error',t,type(e).__name__,str(e)[:80],flush=True);continue
        rows.append(d);f.write_bytes(gzip.compress(json.dumps(rows,indent=2,sort_keys=True).encode(),mtime=0))
        if d['source']=='direct':time.sleep(.33)
        if len(rows)%10==0:print('records',len(rows),flush=True)
    print('records',len(rows),'TTV flags',[(x['tic'],x['flags']['TTV'])for x in rows if x['flags']['TTV']],flush=True)
if __name__=='__main__':run()
