"""Classify Level-2/public metadata control shapes. Never submit a download or follow a link."""
from kp_route import *
def classify(tab,k):
    controls=[]
    for a in tab.find_all(['a','button','input','img','form']):
        disp=[a.get_text(' ',strip=True),*(str(a.get(p,''))for p in ('name','title','alt'))]
        for y in a.find_all('img'):disp.extend([y.get('title',''),y.get('alt','')])
        label=' '.join(disp).lower()
        triggers='koaid lev1 lev2 calibrated level reduced ready preview download public view spectrum'.split()
        d=dict(tag=a.name,flags=[f for f in triggers if f in label])
        d.update({key:shape(v,k)for key,v in a.attrs.items()if key in ('href','action','src')or key.startswith('on')})
        if d['flags'] or any(w for w in list(d.values())[2:] if w['exact'] or w['stem'] or w['flags']):
            controls.append(d)
    return controls
def run():
    ids=authorize(LISTCODE)
    f=P/'forms/shapes.json';assert not f.exists()
    k=ids[0]
    with requests.Session()as s:d,tab=public_form(s,k)
    d.update(listing=LISTCODE,controls=classify(tab,k))
    jwrite(f,d)
    for z in d['controls']:print(z)
if __name__=='__main__':run()
