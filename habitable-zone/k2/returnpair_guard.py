"""Additional directions and prior access chronology. Only names and static metadata."""
from pathlib import Path
import os,re,json
import numpy as np
import pandas as pd
from returnpair_predict import ROOT,data,R,emit,sha
from anchored_catalog import FOCAL
from acquire import A,D
from nearby_catalog import pin
NEW=(('rv','outer/novelrv/stars.csv'),('kic','ttv/relay/proposal.csv'))
EPOCHS=(1998.5,2000.,2016.,2018.,2027.)
def snapshot(parent):
    fields=[];digests={}
    for label,part in NEW:
        p=parent/part
        digests[part]=sha(p.read_bytes())
        v=pd.read_csv(p,dtype=str,keep_default_na=False)
        for i,b in v.iterrows():
            src=b.get('source_id','');tic=b.get('tic','')
            if '471012250'in b.get('aliases',''):tic+=' 471012250'
            fields.append(dict(label=label,row=i,ra=b.get('ra16',b.ra),dec=b.get('dec16',b.dec),epoch=2016. if label=='rv'else 2000.,
                 pmra=b.get('pmra','')or 0.,pmdec=b.get('pmdec','')or 0.,source=src,tic=tic))
    emit(ROOT/'additional.csv',pd.DataFrame(fields))
    pin(ROOT/'additional.json',(json.dumps(digests,indent=2)+'\n').encode())
def history():
    known={e:[]for e in FOCAL}
    for loc,dirs,files in os.walk(A):
        p=Path(loc)
        for f in files:
            s=str(p/f)
            for e in FOCAL:
                if str(e)in s:
                    assert not re.search('(?:_c?|ever|mast)16[._]',s.split(str(e))[-1]),s
                    known[e].append(s)
    for k in known:
        known[k].sort()
        assert all('/test/'not in z for z in known[k])
    pin(ROOT/'chronology.json',(json.dumps(known,indent=2)+'\n').encode())
def angles(r,epoch):
    ra,dec,ref,pmra,pmdec=r
    return np.deg2rad([ra+(epoch-ref)*pmra/(3.6e6*np.cos(np.deg2rad(dec))),dec+(epoch-ref)*pmdec/3.6e6])
def minimum(p,q):
    ret=1.e10
    for e in EPOCHS:
        a,d=angles(p,e)
        for w in EPOCHS:
            b,x=angles(q,w)
            hav=np.sin(.5*(d-x))**2+np.cos(d)*np.cos(x)*np.sin(.5*(a-b))**2
            ret=min(ret,7200.*np.rad2deg(np.arcsin(np.sqrt(hav))))
    return ret
def check():
    z=pd.read_csv(ROOT/'additional.csv',dtype={'source':str,'tic':str},keep_default_na=False)
    m=pd.read_csv(R/'clear.csv',dtype={'Gaia':str,'tid':str})
    r=m[m.epic.isin(FOCAL)]
    assert len(r)==2 and r.test.eq(16).all()and r.nearest.min()>=315.
    earlier=pd.read_csv('design/reseed/c16.csv',dtype={'Gaia':str,'tid':str},keep_default_na=False)
    assert set(r.epic).isdisjoint(earlier.epic)and set(r.Gaia).isdisjoint(earlier.Gaia)and set(r.tid).isdisjoint(earlier.tid)
    rows=[]
    for b in r.itertuples():
        w=(b.ra16,b.dec16,2016.,b.pmra,b.pmdec)
        for k,v in z.groupby('label'):
            sep=min(minimum(w,(a.ra,a.dec,a.epoch,a.pmra,a.pmdec))for a in v.itertuples())
            assert b.Gaia not in set(v.source) and b.tid not in set(' '.join(v.tic).split())
            assert sep>400.
            rows.append(dict(epic=b.epic,guard=k,count=len(v),minimum=sep,limit=400.))
        u=tuple(earlier.itertuples())
        sep=min(minimum(w,(a.ra,a.dec,2000.,0.,0.))for a in u)
        assert sep>315.
        rows.append(dict(epic=b.epic,guard='historical_c16',count=len(u),minimum=sep,limit=315.))
        stamp=json.loads((ROOT/'chronology.json').read_bytes())[str(b.epic)]
        assert all('/test/'not in z and not re.search('(?:_c?|ever|mast)16[._]',z.split(str(b.epic))[-1])for z in stamp)
    x=pd.DataFrame(rows);emit(ROOT/'supplement.csv',x)
    print(x.round(3).to_string(index=False))
if __name__=='__main__':
    import sys
    if sys.argv[1:]==['--snapshot']:snapshot(Path('..'));history()
    check()
