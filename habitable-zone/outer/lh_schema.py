"""Locate public catalogue descriptors only, requesting no table measurements."""
from lh_meta import *
import time
def get():
    ison='J/other/Sci/392.L2348'
    endpoints=['https://cdsarc.cds.unistra.fr/viz-bin/ReadMe/'+ison+'?format=html&tex=true','https://cdsarc.cds.unistra.fr/ftp/cats/'+ison+'/ReadMe','https://vizier.cds.unistra.fr/viz-bin/ReadMe/'+ison+'?format=html']
    notes=[dict(uri=src,status=404)]
    for url in endpoints:
        try:
            r=requests.get(url,timeout=(5,14));b=r.content
            notes.append(dict(uri=url,status=r.status_code,sha256=hashlib.sha256(b).hexdigest(),utc=datetime.datetime.now(datetime.timezone.utc).isoformat()))
            if r.status_code==200 and '1903'in r.text and 'harpn-rv'in r.text and len(b)<250000:
                p=P/('schema.txt'if url.endswith('ReadMe')else 'schema.html')
                print('found',url,len(b));p.write_bytes(b);break
        except Exception as e:notes.append(dict(uri=url,error=type(e).__name__))
        time.sleep(.27)
    (P/'metadata.json').write_text(json.dumps(notes,indent=2,sort_keys=True)+'\n')
if __name__=='__main__':get()
