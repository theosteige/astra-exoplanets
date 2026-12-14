"""Locate only VizieR catalogue definitions, without data queries."""
from lh_meta import *
def check():
    log=[]
    for host in ['vizier.cds.unistra.fr','vizier.cfa.harvard.edu','vizier.u-strasbg.fr']:
        u=f'https://{host}/viz-bin/VizieR-2?-source=J%2Fother%2FSci%2F392.L2348'
        try:
            r=requests.get(u,timeout=(5,16));rec=dict(uri=u,sha=hashlib.sha256(r.content).hexdigest(),status=r.status_code,utc=datetime.datetime.now(datetime.timezone.utc).isoformat())
            log.append(rec);print(host,r.status_code,len(r.content),flush=True)
            if r.status_code==200 and 'harpn-rv'in r.text and '1903'in r.text:
                import re
                txt=re.sub(r'<[^>]*>', ' ',r.text)
                summaries=[' '.join(line.split())for line in txt.splitlines()if 'harpn-rv'in line or 'LHS 1903'in line or 'HARPS-N'in line]
                rec['metadata']=[s[:235]for s in summaries if s][:12]
                print(rec['metadata'][:5],flush=True);break
        except Exception as e:log.append(dict(uri=u,error=type(e).__name__))
    (P/'vizier.json').write_text(json.dumps(log,sort_keys=True,indent=2)+'\n')
if __name__=='__main__':check()
