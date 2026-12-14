"""View the catalogue metadata forms at VizieR, with no data query."""
from uv_meta import *
from nv_schema import columns
def fetch():
    for sid in SOURCES:
        for row in json.loads((UV/(sid+'_description.json')).read_bytes())['tables']:
            path=row['path'];out=UV/(sid+'_'+path.split('/')[-1]+'_schema.json')
            if out.exists():continue
            d=columns(path)
            if d.get('status')==429:raise RuntimeError('cooldown')
            print(path,[r['field']for r in d['fields']],flush=True)
            jwrite(out,d);time.sleep(1.25)
if __name__=='__main__':fetch()
