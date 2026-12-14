"""Public record discovery, bibliographic metadata only."""
from tg_meta import *
import requests
def run():
    p=OUT/'deposits.json';out={}
    for key,url,params in [('zenodo','https://zenodo.org/api/records',dict(q='Teegarden',size=25)),('datacite','https://api.datacite.org/dois',{'query':'Teegarden star','page[size]':100,'fields[dois]':'doi,titles'})]:
        try:
            r=requests.get(url,params=params,timeout=(5,24));r.raise_for_status();j=r.json()
            rows=([dict(identifier=item['id'],title=item['metadata']['title'])for item in j['hits']['hits']]if key=='zenodo'else [dict(identifier=item['id'],title=item['attributes']['titles'][0]['title'])for item in j['data']])
            out[key]=dict(params=params,url=url,sha256=hashlib.sha256(r.content).hexdigest(),rows=rows)
            print(key,len(rows),[(v['identifier'],v['title'][:70])for v in rows if 'star'in v['title'].lower()][:11],flush=True)
        except Exception as e:print(key,type(e).__name__,str(e)[:81],flush=True)
    p.write_text(json.dumps(out,sort_keys=True,indent=2)+'\n')
if __name__=='__main__':run()
