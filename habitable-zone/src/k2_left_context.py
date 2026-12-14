"""Static alias and rotation context, strictly no return data. Run from the campaign workspace."""
from pathlib import Path
from public_records import fetch,stamp,urlencode,hashlib,json,csv,io,time
import sys
D=Path('astra-exoplanets/habitable-zone/provenance/left19')
C=Path('refs/left19')
S=Path('k2/design/left19/sample.csv')
def viz(epic,key,table,fields,where):
    q=urlencode({'-source':table,'-out.max':80,'-out':fields,**where})
    url='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?'+q
    p=C/str(epic)/(key+'.tsv')
    raw=fetch(p,url)
    if not raw:return {'error':'failed to retrieve','url':url}
    lines=[s for s in raw.decode('utf8','replace').splitlines() if s.strip() and not s.startswith('#')]
    rows=[]
    if lines:
        if len(lines)<3 or not lines[2].startswith('---'):raise ValueError(lines[0][:96])
        rows=[{k.strip():v.strip() for k,v in zip(lines[0].split('\t'),s.split('\t'))} for s in lines[3:]]
    assert all(k in fields.split(',') for r in rows for k in r)
    assert all(int(r.get('Campaign',where.get('Campaign',0)))==int(where.get('Campaign',0))for r in rows)
    return {'url':url,'sha256':hashlib.sha256(raw).hexdigest(),'utc':json.loads((p.with_suffix('.tsv.meta')).read_bytes()).get('time',stamp()),'valid':b'#Table' in raw and b'#ERROR' not in raw,'rows':rows}
def sim(epic,ra,de):
    adql=f"SELECT b.main_id, b.otype, b.nbref, i.ids FROM basic AS b JOIN ids AS i ON i.oidref=b.oid WHERE CONTAINS(POINT('ICRS', b.ra,b.dec),CIRCLE('ICRS',{ra},{de},0.0014))=1"
    q=urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=adql))
    url='https://simbad.cfa.harvard.edu/simbad/sim-tap/sync?'+q
    p=C/str(epic)/'sim.csv'
    raw=fetch(p,url)
    if not raw:return {'url':url,'error':'failed to retrieve'}
    return dict(url=url,sha256=hashlib.sha256(raw).hexdigest(),utc=stamp(),valid=b'main_id' in raw[:80],rows=list(csv.DictReader(io.StringIO(raw.decode('utf-8-sig')))))
def get(r):
    e=int(r['epic']);cam=int(r['train'])
    assert cam in (3,12)
    x=dict(epic=e,tic=r['tid'],source=r['source_id'],train=cam,tm=r['tm_name'])
    cone={'-c':r['ra16']+' '+format(float(r['dec16']),'+.10f'),'-c.rs':'45'}
    for k,t,fields,where in [('rotation','J/A+A/635/A43/table2','EPIC,Campaign,Prot,e_Prot,HPeak,Rvar',{'EPIC':e,'Campaign':cam}),
        ('dr3','I/355/gaiadr3','Source,RA_ICRS,DE_ICRS,Plx,pmRA,pmDE,Gmag,BP-RP,RUWE,IPDfmp,NSS,VarFlag',cone),
        ('vsx','B/vsx/vsx','Name,Type,Period',cone),
        ('control',None,None,None)]:
        try:
            v=viz(e,k,t,fields,where) if t else sim(e,r['ra16'],r['dec16'])
            x['simbad' if k=='control'else k]=v
            print(e,k,v.get('valid'),[z.get('main_id',z.get('Prot',z.get('Name',z.get('VarFlag','?'))))for z in v.get('rows',[])][:6],flush=True)
        except Exception as exc: x[k]={'error':str(exc)[:150]};print(k,str(exc)[:100],flush=True)
        time.sleep(.52)
    D.mkdir(parents=True,exist_ok=True)
    (D/(str(e)+'.json')).write_text(json.dumps(x,indent=2)+'\n')
if __name__=='__main__':
    sel={r['epic']:r for r in csv.DictReader(S.open())}
    for a in sys.argv[1:]:get(sel[a])


def literature():
    ids=[json.loads(p.read_text())['simbad']['rows'] for p in sorted(D.glob('24*.json'))]
    names=sorted({i['main_id']for m in ids for i in m})
    adql=("SELECT b.main_id,r.bibcode,r.title FROM basic AS b JOIN has_ref AS h ON h.oidref=b.oid JOIN ref AS r ON h.oidbibref=r.oidbib WHERE b.main_id IN ("+','.join("'"+q.replace("'","''")+"'"for q in names)+") ORDER BY bibcode DESC")
    url='https://simbad.cfa.harvard.edu/simbad/sim-tap/sync?'+urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=adql))
    p=C/('bib_'+hashlib.sha256(url.encode()).hexdigest()[:12]+'.csv')
    raw=fetch(p,url)
    assert raw and b'main_id' in raw[:80]
    rows=list(csv.DictReader(io.StringIO(raw.decode('utf-8-sig'))))
    assert len(rows)==sum(int(i['nbref'])for m in ids for i in m)
    (D/'bibliography.json').write_text(json.dumps(dict(url=url,sha256=hashlib.sha256(raw).hexdigest(),utc=json.loads(p.with_suffix('.csv.meta').read_bytes())['time'],rows=rows),indent=2)+'\n')
    for x in rows:print(x['main_id'][:18],x['bibcode'],x['title'][:62])

