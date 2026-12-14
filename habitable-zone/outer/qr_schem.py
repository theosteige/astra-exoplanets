"""VizieR field-level metadata for prospective northern series and overlap screens."""
from qr_viz import *
from nv_schema import columns
def getids():
    wanted={'GJ 3988','GJ 1151','Wolf 1069','KOBE-1','HD 176986','TOI-5789','GJ 3998','HD 48948','G 261-6','G 264-012','GJ 536','Gl 725 A'}
    out=[]
    for z in map(json.loads,(Q/'viz.jsonl').read_text().splitlines()):
        stars=sorted(wanted&set(z['hosts']))
        if not stars:continue
        for t in z['tables']:
            if t['n']>=30 and (t['rv']or 'activ' in t['description'])and 'gj724'not in t['path']:
                out.append(t['path'])
    return sorted(set(out))
def run():
    f=Q/'schema.jsonl';seen={q['path']for q in map(json.loads,f.read_text().splitlines())if q['fields']} if f.is_file()else set()
    for path in getids():
        if path in seen:continue
        z=columns(path)
        if z.get('status')==429:break
        with f.open('a')as g:g.write(json.dumps(z,sort_keys=True)+'\n')
        print(path,[q['field']for q in z['fields']][:16],flush=True)
        time.sleep(2.)
if __name__=='__main__':run()
