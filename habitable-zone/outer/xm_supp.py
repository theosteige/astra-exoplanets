"""Catalog form instrumentation notes, no observation rows or dates."""
from xm_reg import *
from nv_schema import columns
from html import unescape
EXTRA='J/MNRAS/545/F1703/rv-ha'
def notes(path):
    info,b=get('https://vizier.cfa.harvard.edu/viz-bin/VizieR-3',{'-source':path},30)
    if info.get('status')==429:raise RuntimeError('cooldown')
    text=unescape(re.sub(r'<[^>]*>',' ',b.decode(errors='ignore')))
    txt=' '.join(text.split())
    # Match metadata behind field definitions only. Keep instrument text, never any apparent date or RV value.
    keep=[]
    for m in re.finditer(r'Note \([0-9]+\):[^:]{0,1770}(?=Note \([0-9]+\):|Post annotation|CDS|$)',txt,re.I):
        z=m.group()
        if re.search(r'(?:instrument|flag|arm|split|spectrograph)',z,re.I)and not re.search(r'\d{4,}[.-]\d|\d{3,}:\d{2}|\d\.\d\d\d\d',z):keep.append(z[:450])
    return dict(info,path=path,notes=keep)
def getmore():
    if not (XM/'gliese12.json').exists():
        q=columns(EXTRA)
        if q.get('status')==429:raise RuntimeError('cooldown')
        jwrite(XM/'gliese12.json',q)
        print('Gliese',q.get('status'),[m['field']for m in q['fields']],flush=True)
    p=XM/'notes.jsonl'
    done={x['path'] for x in map(json.loads,p.read_text().splitlines())} if p.exists()else set()
    for k in [EXTRA,'J/A+A/700/A242/tablea1','J/A+A/700/A242/tablea4','J/AJ/170/335/tablea1','J/AJ/169/109/fig2']:
        if k in done:continue
        time.sleep(1.5)
        d=notes(k)
        with p.open('a')as f:f.write(json.dumps(d,sort_keys=True)+'\n')
        print(k,d.get('status'),len(d['notes']),flush=True)
if __name__=='__main__':getmore()
