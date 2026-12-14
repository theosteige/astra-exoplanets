"""Gaia DR3 cone of bright neighbors for resolving anomalous CADC aggregate coordinates."""
from dt_static import *
from jr_dates import ENDPOINT,parse_tsv
from sp_positions import move,vec
def run():
    entries=[];fields='Source RA_ICRS DE_ICRS pmRA pmDE Gmag Plx RUWE'.split()
    for s in read(U/'stars.csv'):
        lab=s['target_name'];f=U/('cone_'+lab+'.csv.gz');m=f.with_suffix('.json')
        if (U/'time_lock.json').exists():raise ValueError('sealed')
        q={'-source':'I/355/gaiadr3','-c':s['ra16']+' +'+s['dec16'],'-c.rs':'90','-out':','.join(fields),'-out.max':'1000','-out.form':'TSV'}
        if m.exists():
            if not f.exists()or json.loads(m.read_bytes())['digest']!=dig(f):raise ValueError('receipt')
            v=read(f)
        else:
            h,b=get(ENDPOINT,q,50)
            if h.get('status')!=200:
                jwrite(m,h);raise ValueError('transport '+str(h.get('status')))
            try:v=parse_tsv(b,fields)
            except Exception:
                jwrite(m,dict(h,fields=[line for line in b.decode('utf-8-sig').splitlines()if not line.startswith('#')and line][:1]));raise
            if len(v)>=1000 or sum(r['Source']==s['source_id']for r in v)!=1:raise ValueError('cone')
            write(f,v);jwrite(m,dict(h,digest=dig(f),count=len(v)));time.sleep(1.5)
        target=next(q for q in v if q['Source']==s['source_id'])
        box=next(q for q in read(U/'named.csv.gz')if q['target_name']==lab)
        seen=read(U/('near_'+lab+'.csv.gz'));assert len(seen)==1 and seen[0]['target_name']==lab and seen[0]['n_obs']==box['n_obs']==s['n_obs']
        ref=vec(num(box['c1avg']),num(box['c2avg']))
        dr=max(dist(ref,vec(num(box['c1'+i]),num(box['c2'+j])))for i in ('min','max')for j in ('min','max'))
        for z in v:
            m1,m2=[num(z[q])for q in ('pmRA','pmDE')]
            if not np.isfinite(m1+m2):m1=m2=0.
            sep=lambda y:dist(ref,move(num(z['RA_ICRS']),num(z['DE_ICRS']),m1,m2,y))
            entries.append(dict(host=lab,source=z['Source'],target=int(z['Source']==s['source_id']),gmag=z['Gmag'],delta=num(z['Gmag'])-num(target['Gmag']),box_radius=dr,centroid_J2000=sep(2000.),centroid_2016=sep(2016.),centroid_2019=sep(2019.),centroid_2027=sep(2027.),best=min(sep(y)for y in np.arange(1998.,2028.01,.25))))
        print(lab,len(v),[(w['target'],round(w['best'],2),w['gmag'],round(w['centroid_2019'],2))for w in sorted([z for z in entries if z['host']==lab],key=lambda z:z['best'])[:5]])
    f=U/'geometry.csv'
    if not f.exists():write(f,entries)
if __name__=='__main__':run()
