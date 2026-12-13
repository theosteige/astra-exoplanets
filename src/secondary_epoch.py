"""Collect additional Gaia epoch measurements for stars sharing the TESS aperture."""
import hip_skypatrol as sp
from time import sleep
def read(path,key):
    if not (sp.LOC/(key+'.json')).exists():sleep(4.)
    try:return sp.get(path,key)
    except Exception as e:
        if getattr(getattr(e,'response',None),'status_code',0)==429:
            raise SystemExit('Rate limit, stopping. Retry-After '+str(e.response.headers.get('Retry-After')))
        raise
from pathlib import Path
import json,pandas as pd,sys
from httpdata import parallel
stars={110707531:[5612296373436020224,5612299328373515520,5612296373436018432],
72748794:[5117974667336820480],
425561347:[6756796546689632128,6756796546685750272,6756796546685746176,6756796512326012160]}
def get(t):
    for star in stars[t]:
        sp.LOC=Path('data/focused')/str(t)/'sky'/str(star);sp.LOC.mkdir(exist_ok=True)
        try:a=read('stars/gaia/dr4/'+str(star),'matching')
        except Exception:continue
        if not a.get('matches'):print(star,'non-match');continue
        name=str(a['matches'][0]['star_id'])
        for k,u in [('epoch','/gaia/photometry'),('gaia','/gaia')]:
            try:
                z=read('stars/'+name+u,k)
                print('got',t,star,name,z.get('source_id'),flush=True)
            except Exception as e:print(str(e)[:85],flush=True)
if __name__=='__main__':
    for t in (list(map(int,sys.argv[1:])) or stars):get(t)
