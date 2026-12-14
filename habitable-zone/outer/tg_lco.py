"""Read only aggregate frame counts from the public LCO API.
Consume at most the first 24 bytes of each response. Stop before the next key.
"""
from tg_meta import *
import requests,re
def count(params):
    url='https://archive-api.lco.global/frames/'
    with requests.get(url,params=params,stream=True,timeout=(6,22),headers={'Accept':'application/json','Accept-Encoding':'identity'})as r:
        r.raise_for_status()
        chunk=bytearray()
        for char in r.iter_content(chunk_size=1):
            chunk.extend(char)
            if char==b','or len(chunk)>23:break
        m=re.fullmatch(rb'\s*\{\s*"count"\s*:\s*(\d+)\s*,',bytes(chunk))
        if not m:raise ValueError('missing count prefix, no row inspection')
        return dict(endpoint=url,params=params,n=int(m[1]))
def run():
    t={}
    for name,(a,b)in STAR.items():
        for tag,params in [('reduced',{'reduction_level':91,'configuration_type':'EXPOSE'}),('all',{})]:
            key=name+'_'+tag
            try:
                q={'covers':f'POINT({a} {b})','limit':100,**params}
                t[key]=count(q);print(key,t[key]['n'],flush=True)
            except Exception as e:print(key,type(e).__name__,str(e)[:90],flush=True)
    (OUT/'lco.json').write_text(json.dumps(t,indent=2,sort_keys=True)+'\n')
if __name__=='__main__':run()
