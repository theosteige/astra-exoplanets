"""Journal resource descriptions across RV surveys and rotation data. Registry only."""
from jr_lit import J
from nv_base import *
COLS=['ivoid','res_title','table_name','table_description','nrows']
def clauses():
    q={
       'spectro':'MAROON|NIRPS|CARMENES|SPIRou|NEID RV|IRD RV|Subaru/IRD|HPF RV|planet finder|HADES|TESS-Keck|Zechmeister|GIANO|KPF RV|IRD-SSP|iSHELL|CRIRES+|ESPRESSO RV|SOPHIE RV|RVSearch',
       'cool':'M-dwarf|M dwarf|M-type|mid-M|late-M|early-M|cool dwarf|cool star|low-mass star|low mass star|very low mass|ultracool|red dwarf|solar neighbourhood|solar neighborhood',
       'young':'rotation of|rotations of|rotation and activity|rotational modulation|rotation periods|young planets|spectropolarimetry|spectropolarimetric|chromaticity|chromatic index|surface magnetic|stellar rotation',
       'named':'GJ |Gliese |Gl |Barnard|Teegarden|Kapteyn|Lalande|Proxima|Ross |Wolf |TRAPPIST-1|AU Mic|AD Leo|YZ Cet|V830 Tau|EV Lac|DS Tuc|HIP 67522|V1298 Tau|K2-18|LHS ',
       'diagnostic':'systematics in radial|RV activity|line-by-line|template matching|stellar signals|RV signal|RV extraction|Doppler shift|activity mitigation|exoplanet survey|activity indicator|stellar variability|radial-velocity monitoring|planet-finder|radial-velocity time|RV data|RV time series|RV time-series'}
    for key,v in q.items():yield key,' OR '.join("1=ivo_nocasematch(res_title,'%"+t+"%')"for t in v.split('|'))
def lookup():
    for key,t in clauses():
        f=J/(key+'.csv.gz');g=J/(key+'.json')
        if g.exists():continue
        sql="SELECT TOP 14000 "+','.join(COLS)+" FROM rr.res_table NATURAL JOIN rr.resource WHERE ivoid LIKE 'ivo://cds.vizier/j/%' AND ("+t+")"
        info,b=get('https://dc.g-vo.org/tap/sync',dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=sql),65)
        if info.get('status')==429:raise RuntimeError('cooldown')
        rows=[]
        if info.get('status')==200 and b.strip() and not b.strip().startswith(b'<'):
            rows=list(csv.DictReader(io.StringIO(b.decode('utf-8-sig'))))
            if any(set(x)!=set(COLS)for x in rows):raise ValueError('shape')
            if rows:write(f,rows);info.update(records=len(rows),extracted=dig(f))
        if not rows:info.update(status_text=b[:170].decode('utf-8','replace'))
        print(key,info.get('status',info.get('error')),len(rows),flush=True)
        jwrite(g,info);time.sleep(1.8)
def shortlist():
    old=set(r['table_name']for r in read('xm/velocities.csv.gz'))
    active=set(r['path']for d in ['xm','yields']for r in read(Path(d)/'catalogs.csv'))
    allrows={};seen=set()
    for stem,_ in clauses():
        f=J/(stem+'.csv.gz')
        if not f.exists():continue
        for r in read(f):
            k=r['table_name'];seen.add(k)
            if k in active:continue
            m=re.match(r'J/([^/]+)/(\d+)/([^/]+)',k)
            if not m:continue
            journal,vol=m[1],int(m[2])
            if vol<{'A+A':650,'AJ':161,'ApJ':900,'ApJS':250,'MNRAS':500,'PASJ':72,'PASP':130}.get(journal,0):continue
            if not re.search(r'\bRVs?\b|radial.veloc|rv[0-9]|velocity curve|activity|spectropolarim|magnetic field|rotation|NIRPS|HPF|SPIRou|CARMENES|MAROON|HARPS|SOPHIE|NEID|chromatic',r['table_description']+r['res_title'],re.I):continue
            allrows[k]=dict(old_table=int(k in old),**r)
    print('total',len(seen),'selected',len(allrows),'new',len(set(allrows)-old))
    if allrows:write(J/'registry.csv',list(allrows.values()))
if __name__=='__main__':
    if (J/'time_lock.json').exists():raise ValueError('sealed')
    lookup();shortlist()
