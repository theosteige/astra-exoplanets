"""Catalogue forms and descriptions only for possible public instruments for Wolf 918."""
from nv_schema import columns
from nv_viz import *
W=Path('wolf')
CAT='J/A+A/702/A68'
def fetch():
    W.mkdir(exist_ok=True);f=W/'hires25.json'
    if f.exists():raise FileExistsError
    d,b=get('https://vizier.cfa.harvard.edu/viz-bin/VizieR-2',{'-source':CAT},25)
    if d.get('status')==429:raise RuntimeError('cooldown')
    tables=table_rows(b);jwrite(f,dict(d,tables=tables));print(d['status'],tables,flush=True)
    for q in tables:
        src=q['path'];path=W/('form_'+src.split('/')[-1]+'.json')
        if not src.startswith(CAT+'/'):continue
        time.sleep(1.4);a=columns(src)
        if a.get('status')==429:raise RuntimeError('cooldown')
        jwrite(path,a);print(src,[x['field']for x in a['fields']],flush=True)
if __name__=='__main__':fetch()
