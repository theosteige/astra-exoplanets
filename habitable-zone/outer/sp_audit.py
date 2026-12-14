"""Header integrity and version, object and date checks on the 2,407 authorized products."""
from sp_reduce import *
def audit(rows,idx):
    time0=datetime.datetime.fromisoformat('2026-12-14T05:02:52+00:00')
    a=read(SP/'allocation.csv.gz')
    if Counter(q['decision']for q in a)!=dict(D=2407,R=1506,X=874):raise ValueError('scope')
    N=[{x['night']for x in a if x['decision']==arm}for arm in ('D','R')]
    if len(N[0])!=401 or len(N[1])!=236 or N[0]&N[1]:raise ValueError('instrument date overlap')
    if [x['key']for x in a if x['decision']=='D']!=list(idx):raise ValueError('roles')
    log=[];groups=defaultdict(list)
    for r in rows:
        t=datetime.datetime.fromisoformat(r['utc'])
        if t<time0:raise ValueError('predates verification')
        k=r['key'];x=idx[k]
        if r['night']not in N[0]or r['night']in N[1]or r['uri']!='cadc:CFHT/'+k+'v.fits':raise ValueError('product')
        d=r.get('data',{});bjd=num(d.get('BJD'));mjd=num(d.get('MJDMID'))
        off_sec=(bjd-num(x['approx_bjd']))*86400.;utc_sec=(mjd-num(x['mjd']))*86400.
        valid=validate(r,x);hdr=bool(d)
        if hdr:
            resp=r['attempts'][-1]
            if resp['limit'] not in (172800,288000) or resp['n']>resp['limit']or resp['n']<r['header_end']or resp['status']not in (200,206)or not re.fullmatch('[0-9a-f]{64}',resp['sha256']):raise ValueError('range receipt')
            if valid=='' and (int(mjd)!=int(x['night'])or not match(x,d)):raise ValueError('failed source ID')
        z=dict(star=x['star'],key=k,night=x['night'],response=r.get('error','OK'),n_attempts=len(r['attempts']),size=sum(a.get('n',0)for a in r['attempts']),version=d.get('VERSION',''),kind=d.get('DPRTYPE',''),
                name=d.get('OBJECT',''),label=d.get('DRSOBJN',''),idmatch=int(match(x,d)),delta_s=off_sec,utc_s=utc_sec,valid=valid or 'accepted')
        log.append(z);groups[x['star']].append(z)
    groups2=[]
    for star,items in groups.items():
        for version,kind in sorted(set((q['version'],q['kind'])for q in items)):
            vals=[x for x in items if x['version']==version and x['kind']==kind]
            keep=[r for r in vals if r['valid']=='accepted']
            def qmax(k):return max([abs(x[k])for x in keep],default=0.)
            groups2.append(dict(star=star,version=version,kind=kind,input=len(vals),matches=sum(r['idmatch']for r in vals),preclip=len(keep),
                         nights=len(set(r['night']for r in keep)),max_BJD_s=qmax('delta_s'),max_UTC_s=qmax('utc_s'),max_difference_s=max([abs(r['delta_s']-r['utc_s'])for r in keep],default=0.)))
    return log,groups2
def run():
    rows,idx=load();log,tab=audit(rows,idx)
    write(SP/'acquisition.csv.gz',log);write(SP/'versions.csv',tab)
    print(len(log),sum(x['size'] for x in log),Counter(q['valid']for q in log))
    print(min(q['utc']for q in rows),max(q['utc']for q in rows))
if __name__=='__main__':run()
