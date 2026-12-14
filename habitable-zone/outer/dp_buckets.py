"""Resolve binary64 aliases by exact integer intervals in a public stellar catalog. No measurements."""
from dp_gaia import *
def range_for(text):
    x=int(text)
    if int(float(x))!=x:raise ValueError('not binary64')
    lo=hi=x
    while int(float(lo-1))==x:lo-=1
    while int(float(hi+1))==x:hi+=1
    return lo,hi
def pulls():
    t=DST/'south.csv'
    if not t.exists():write(t,protocol())
    assert read(t)==[{k:'' if v is None else v for k,v in row.items()}for row in protocol()]
    data=read(t);totals=[];log=[]
    for group,n0 in enumerate(range(0,len(data),12)):
        x=data[n0:n0+12]
        if shutil.disk_usage('.').free<10*1024**3:raise ValueError('space')
        m=DST/f'bucket{group}.json';f=m.with_suffix('.csv')
        if m.exists():raise ValueError('sealed')
        e=[]
        for t in x:
            lo,hi=range_for(t['gaia_source_id'])
            e.append('(source_id BETWEEN '+str(lo)+' AND '+str(hi)+')')
        cols='source_id ra dec pmra pmdec parallax phot_g_mean_mag ruwe'.split()
        ok=False;attempts=[]
        for base,table in [('https://dc.zah.uni-heidelberg.de/tap/sync','gaia.dr3lite'),('https://gea.esac.esa.int/tap-server/tap/sync','gaiadr3.gaia_source')]:
            q='SELECT '+','.join(cols)+' FROM '+table+' WHERE '+' OR '.join(e)
            h,b=get(base,dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q,MAXREC='1200'),36)
            attempts.append(h)
            if h.get('status')==429:break
            if h.get('status')==200 and b.lower().startswith(b'source_id,ra,dec'):
                r=list(csv.DictReader(io.StringIO(b.decode('utf-8-sig'))))
                if len(r)<1200 and r and list(r[0])==cols and all(a['source_id'].isdigit() for a in r):
                    grp=Counter(int(float(a['source_id']))for a in r)
                    h.update(valid=len(r),missing=[a['target_name'] for a in x if int(a['gaia_source_id'])not in grp])
                    if not h['missing']:
                        write(f,r);h.update(output=dig(f));ok=True
                        print(group,len(r),Counter(grp.values()),flush=True);break
            print('response',group,h.get('status',h.get('error')),len(b),flush=True);time.sleep(2.)
        jwrite(m,attempts)
        if not ok:break
        time.sleep(1.5)
if __name__=='__main__':pulls()
