"""Compute lower/upper bounds from LCO page availability only.
The official API states total counts may be estimated. Stop at the first opening brace of a frame, before reading any of its fields.
"""
from tg_lco import *
def there(params,offset):
    url='https://archive-api.lco.global/frames/'
    with requests.get(url,params={**params,'limit':1,'offset':offset},stream=True,timeout=(6,30),headers={'Accept':'application/json','Accept-Encoding':'identity'})as r:
        r.raise_for_status()
        chunk=bytearray()
        for char in r.iter_content(chunk_size=1):
            chunk.extend(char)
            if char in [b']',b'{'] and re.search(rb'"results"\s*:\s*\[\s*[\]\{]$',bytes(chunk)):return char==b'{'
            if len(chunk)>1500:raise ValueError('no safe results marker')
        raise ValueError('empty response')
def run():
    out={}
    for name,(a,b)in STAR.items():
        params={'covers':f'POINT({a} {b})','reduction_level':91,'configuration_type':'EXPOSE'}
        steps=[]
        for n in [0,99,499,1999,7999,31999]:
            try:
                yes=there(params,n)
                steps.append(dict(offset=n,row_exists=yes));print(name,n,yes,flush=True)
                if not yes:break
            except Exception as e:print(name,n,type(e).__name__,str(e)[:77],flush=True);break
        out[name]=dict(query=params,bounds=steps)
    (OUT/'lco_bounds.json').write_text(json.dumps(out,indent=2,sort_keys=True)+'\n')
if __name__=='__main__':run()
