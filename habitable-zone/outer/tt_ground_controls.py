"""Verify identifiers from independent catalog products and project counts alone."""
from tt_roster import *
from datetime import datetime,timezone
import requests
IDS={'TT001':('22233480','TOI-4438 b','4606416269652179328'),'TT064':('259377017','TOI-270 c','4781196115469953024'),'TT088':('332477926','TOI-1754.01','1422202558064520576')}
G=V/'ground'
def run():
    if (G/'lock.json').exists():raise FileExistsError('frozen')
    fop={x['tic']:x for x in json.load(gzip.open(V/'fop_final.json.gz'))}
    out={}
    for i,(t,n,g) in IDS.items():
        r=next(z for z in read(V/'objects.csv')if z['id']==i);assert (r['tic'],r['name'])==(t,n)
        f=fop[t];assert 'TIC '+t in f['host'] and 'Gaia DR3 '+g in f['host'] and n.split()[0].split('.')[0]in f['host']
        assert min(abs(float(z['per'])-float(r['period'])) for z in f['planet_parameters']if z.get('per'))<.0001
        a=requests.get(f['url'],timeout=(8,50));a.raise_for_status();d=a.json()
        dig=hashlib.sha256(a.content).hexdigest()
        assert dig==f['raw_sha256'] and d['basic_info']['star_names']==f['host']
        m=Counter('|'.join(str(x.get(k)or'')for k in ['ftype','fext'])for x in d['files'] if x['ftype']in ('Light_Curve','Photometry'))
        sites=Counter('|'.join(str(x.get(k)or'')for k in ['tstel','tscam'])for x in d['time_series'])
        out[t]=dict(id=i,name=n,gaia=g,period=r['period'],tic=t,raw_sha256=dig,url=f['url'],utc=datetime.now(timezone.utc).isoformat(),counts=m,sites=sites)
        print(t,n,dict(m),dict(sites),flush=True)
    (G/'sources.json').write_text(json.dumps(out,sort_keys=True,indent=2)+'\n')
if __name__=='__main__':run()
