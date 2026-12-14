"""Search only the TAP schema for VizieR data product names and column metadata."""
from lh_meta import *
import time
def run():
    base='https://tapvizier.cds.unistra.fr/TAPVizieR/tap/sync'
    out=[];files=[('review',"SELECT TOP 50 table_name,description FROM TAP_SCHEMA.tables WHERE table_name LIKE '%392.L2348%'"),('lookup',"SELECT TOP 50 table_name,description FROM TAP_SCHEMA.tables WHERE description LIKE '%LHS 1903%'")]
    for key,query in files:
        try:
            r=requests.get(base,params=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=query),timeout=(7,35));notes=dict(uri=r.url,sha=hashlib.sha256(r.content).hexdigest(),status=r.status_code,utc=datetime.datetime.now(datetime.timezone.utc).isoformat())
            print(key,r.status_code,len(r.content),r.text[:260])
            if r.status_code==200 and len(r.content)<100000:
                p=P/(key+'.csv');p.write_bytes(r.content);notes['table']=p.name
            out.append(notes)
        except Exception as e:print('failed',type(e).__name__)
        time.sleep(.4)
    (P/'tap.json').write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
if __name__=='__main__':run()
