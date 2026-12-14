"""Raw ExoFOP JSON and public metadata only. No uploaded measurement assets are downloaded."""
import re,json,collections,time
from ch_inventory import C,now,read,write
import prior_art
from ch_clocks import star
def run():
    prior_art.root=C/'records'
    ids=set()
    for mode in ['dense','guided']:
        for f in (C/mode).glob('*.json'):
            for x in json.loads(f.read_bytes())['rows']:
                if x['screen']or(mode=='guided'and x['sign']==1 and x['score']>4.75):ids.add(int(x['tic']))
    ids.update(int(x['tic']) for x in read(C/'pairs.csv')if x['sign']=='1')
    result=[]
    for t in sorted(ids):
        h=star(t)
        try:
            prior_art.check(t,h.name)
            p=prior_art.root/str(t)/'metadata.json';m=json.loads(p.read_bytes())
            data=json.loads((p.parent/'exofop.json').read_bytes())
            tags=[v for k,v in m.items()if k=='tags']
            models=sorted(set(str(x.get('per',''))for x in m['planet_parameters']if x.get('per')))
            result.append(dict(tic=t,host=h.name,raw_sha256=m['sha256'],status='ok',models=' '.join(models),tags=len(m['tags']),file_count=len(m['uploaded_files']),url=m['exofop']))
        except Exception as e:
            print('error',t,type(e).__name__,str(e)[:85],flush=True)
            result.append(dict(tic=t,host=h.name,raw_sha256='',status=type(e).__name__,models='',tags='',file_count='',url=''))
        time.sleep(.22)
    write('exofop.csv',result);print('total',len(result),collections.Counter(r['status']for r in result))
if __name__=='__main__':run()
