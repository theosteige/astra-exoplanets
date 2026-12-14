"""Aggregate guard and calibrations. No new observation dates or measurement values."""
from jr_guard import *
import jr_guard,dt_guard
G=Path('gaps');STAR='GJ 849';SJ=Path('spjoint')
def star():
    if (G/'stars.csv').exists()or (G/'time_lock.json').exists():raise ValueError('sealed')
    s,=[q for q in read(SJ/'stars.csv')if q['target_name']=='Gl849']
    if s['source_id']!='2627117287488522240'or s['tic']!='248027247':raise ValueError('direction')
    vals=read(SJ/'public/models.csv.gz')
    known=[q for q in vals if q['hostname']==STAR]
    if not known or set([x['pl_name']for x in known])!={'GJ 849 b','GJ 849 c'}:raise ValueError('models')
    par=[];converge=[]
    for x in known:
        m,r,t=map(num,[x['st_mass'],x['st_rad'],x['st_teff']])
        if np.isfinite(m+r+t)and 0<m<.55:
            q=hz(r,m,t)
            par.append(dict(source='NEA',planet=x['pl_name'],period=x['pl_orbper'],M=m,R=r,T=t,pin=q[0],pgh=q[1],pmg=q[2],pout=q[3]))
            if x['pl_orbper']in ('1925.31000000000','5990.00000000000'):converge.append(x)
    alt='GJ849|Gl849|Gl 849|Gliese 849|Gliese849|hip109388|HIP109388|BD-05  5715|BD-055715|Gaia DR3 '+s['source_id']+'|TIC '+s['tic']+'|2MASS J'+s['tm']
    x=dict(hostname=STAR,target_name='Gl849',hip_name='HIP 109388',hd_name='',tm=s['tm'],aliases=s['aliases']+'|'+alt,ra=s['ra16'],dec=s['dec16'],sy_pmra=s['pmra'],sy_pmdec=s['pmdec'],st_mass=s['mass'],st_rad=s['radius'],st_teff=s['teff'],st_rotp='40.45')
    for key in ['tic','source_id','ra16','dec16','pmra','pmdec','plx','ruwe','ipd','pin','pout','K3','K10','prior']:x[key]=s[key]
    x.update(pgh=s['prun'],pmg=s['pmax'])
    write(G/'stars.csv',[x]);write(G/'stellar.csv',par)
    print(s['target_name'],s['tic'],len(known),len(par))
def audit():
    jr_guard.J=G;dt_guard.U=G;prev=xm_guard.extras
    def extra():
        yield from prev()
        for tag,p,fields in [('JR8','novelrv/stars.csv','tic source_id ra16 dec16 pmra pmdec'),('DT2','pairir/stars.csv','tic source_id ra16 dec16 pmra pmdec'),('K2-twovisit','../k2/tmp/twovisit/member.csv','tid Gaia ra dec pmra pmdec'),('Kp-remnant','../ttv/remnant/proposal.csv','KIC ra dec'),('OP','ohp/stars.csv','tic source_id ra16 dec16 pmra pmdec'),('Kp-fallback','../ttv/fallback/pairs.csv','KIC ra dec')]:
            yield tag,xm_guard.fieldlist(Path(p),fields.split())
    xm_guard.extras=extra;jr_guard.audit();dt_guard.run()
if __name__=='__main__':
    if sys.argv[1]=='star':star()
    elif sys.argv[1]=='audit':audit()
    else:raise ValueError('mode')
