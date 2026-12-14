"""Split the failed bibliographic query and include recent mixed spectroscopy/survey tables."""
from jr_registry import *
def requests_catalogues():
    s="ivoid LIKE 'ivo://cds.vizier/j/%' AND "
    groups=[('gj','GJ |Gliese |Barnard|Teegarden|Kapteyn|Lalande|Proxima|Ross |Wolf |LHS '),('young2','AU Mic|AD Leo|YZ Cet|V830 Tau|EV Lac|DS Tuc|HIP 67522|V1298 Tau|K2-18|Trappist|Barnard|young M|AB Dor|Beta Pic'),('surveys','ESPRESSO|NEID|ExoClock|RV time|exoplanets|SOPHIE|HARPS-N|HARPS|chromatic|chromospheric|IRD survey|chromospher|stellar magnetism|HATSouth|planet search|active dwarfs|active stars')]
    for k,t in groups:yield k,s+'('+' OR '.join("1=ivo_nocasematch(res_title,'%"+v+"%')"for v in t.split('|'))+')'
    for k,lo,hi in [('recent_aa','a+a/688/','a+a/720/'),('recent_aj','aj/168/','aj/175/'),('recent_mnras','mnras/532/','mnras/555/'),('recent_apj','apj/965/','apj/a')]:
        yield k,"ivoid>='ivo://cds.vizier/j/"+lo+"' AND ivoid<'ivo://cds.vizier/j/"+hi+"'"
def main():
    for name,conditional in requests_catalogues():
        p=J/(name+'.json');q=J/(name+'.csv.gz')
        if p.exists():continue
        sql="SELECT TOP 14000 "+','.join(COLS)+" FROM rr.res_table NATURAL JOIN rr.resource WHERE "+conditional
        m,b=get('https://dc.g-vo.org/tap/sync',dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=sql),45)
        if m.get('status')==429:raise ValueError('cooldown')
        rows=[]
        if m.get('status')==200 and b.strip()and not b.strip().startswith(b'<'):
            rows=list(csv.DictReader(io.StringIO(b.decode('utf-8-sig'))))
            if any(set(x)!=set(COLS)for x in rows):raise ValueError('scope')
            if rows:write(q,rows);m.update(records=len(rows),extracted=dig(q))
        if not rows:
            m.update(summary=' '.join(re.sub('<[^>]*>',' ',b.decode(errors='ignore')).split())[:260])
        jwrite(p,m);print(name,m.get('status',m.get('error')),len(rows),m.get('summary','')[:80],flush=True)
        time.sleep(1.9)
if __name__=='__main__':
    if (J/'time_lock.json').exists():raise ValueError('prior')
    main()
