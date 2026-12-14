"""Two-target discovery search. The only input is D or explicit synthetic data."""
from hx_model import *
def aliases_hz(s,p):
    probes=[INNER[s.id],INNER[s.id]/2.,ROT[s.id],ROT2[s.id],29.53059,365.2569/2.,365.2569,27.3217]
    if s.id==ID1:probes.extend([66.,33.,16.5,14.9617,14.9])
    else:probes.extend([15.,32.,37.])
    reasons=[]
    for x in probes:
        for mult in [1.,.5,2.]:
            f=1./(x*mult)
            for offset in (-1./YEAR,0.,1./YEAR,-1./29.53059,1./29.53059):
                v=abs(f+offset)
                if abs(v-1./p)*np.ptp(s.t)<=1.:reasons.append('%.6g*%g:%+.6g'%(x,mult,offset))
    if s.id==ID1 and abs(p-66.)<2.:reasons.append('66d-prior')
    return '|'.join(reasons)
def indicators(s,p):
    a=np.column_stack([*(s.era==v for v in sorted(set(s.era))),(s.t-np.mean(s.t))/YEAR])
    for name in VAR:
        z,mask=proxy(s,name)
        if mask.sum()<18:continue
        u=cut(s,mask);u.err=np.ones(len(u.t));x=a[mask]
        fit=build(u,x,z[mask]);q=point(fit,p)
        yield dict(id=s.id,proxy=name,n=len(u.t),P=p,z=q['raw_z'],phase=q['phase'],p_fixed=q['p_fixed'])
def check_by(s,p,phi):
    t=s.t
    masks=[('full',np.ones(len(t),bool)),('first',t<=np.median(t)),('second',t>np.median(t))]
    masks.extend((str(i),s.inst==i)for i in sorted(set(s.inst)))
    years=np.floor((t-min(t))/YEAR)
    for y in sorted(set(years)):
        if sum(years==y)>=4:masks.append(('drop%02d'%int(y),years!=y))
    for name,q in masks:
        if sum(q)<19:continue
        u=cut(s,q);a=fitset(u,'basic');r=point(a,p)
        yield dict(id=s.id,selection=name,n=len(u.t),P=p,freeK=r['A'],phase=r['phase'],alignment=np.cos(r['phase']-phi),**coherent(a,p,phi))
def experiments(a,w):
    s=a.s;t=s.t
    for f in [.12,.35,.61,.88]:
        p=s.star['lo']*(s.star['hi']/s.star['lo'])**f
        for phase in [0.,np.pi/3,2*np.pi/3]:
            h=project(a,np.cos(2*np.pi*(t-REF)/p-phase))
            for mass in (3.,10.):
                for choice in (-1.,1.):
                    amp=choice*K(mass,p,s.star['mass']);v=a.r+amp*h
                    score=(v@w.c)**2+(v@w.d)**2;k=int(np.argmax(score));beta=(v@h)/(h@h)
                    z=beta/np.sqrt((v@v-(v@h)**2/(h@h))/((a.dof-1)*(h@h)))
                    yield dict(id=s.id,P=p,phase=phase,mass=mass,sign=choice,added=amp,fitted=beta,z=z,peak=w.p[k],recovered=int(abs(1./w.p[k]-1./p)*np.ptp(t)<.5 and z*choice>=4.))
def search(data,key,tiny=False):
    s=collect(data,key);a=fitset(s);p=scan_grid(s);w=grid(a,p);sel=localpeaks(a,p,w,n=6)
    boot=wild(a,w,sel,draws=63 if tiny else 4095,seed=741185+int(key[1:]))
    for v in boot:
        v.pop('bonf5');v['adj2']=min(1.,2*v['p']);v['primary']=int(v['rank']==1 and v['days']==7)
    candidates=[]
    for j,per in enumerate(sel):
        r=profile(a,per)
        candidates.append(dict(id=key,n=len(a.t),rank=j+1,grid=len(p),**r,aliases=aliases_hz(s,r['P'])))
    fit=candidates[0];q=fit['P'];phi=fit['phase']
    ctrl=control(s);diagnostics=list(check_by(s,q,phi));signals=list(indicators(s,q));injected=list(experiments(a,w))
    tests=[];details=[]
    for mode in MODES:
        u=collect(data,key,mode)if mode in ['native','drs','strict','tight','loose','offset']else s
        b=fitset(u,mode);beta=coherent(b,q,phi);k=point(b,q);g=grid(b,p);top=g.p[int(np.argmax(g.gain))]
        tests.append(dict(id=key,mode=mode,n=len(u.t),P=q,freeK=k['A'],freephase=k['phase'],peak=top,**beta))
        if mode=='main'or u is not s:details.extend(u.info)
    pvals={x['days']:x['adj2']for x in boot if x['rank']==1}
    stable=[r for r in tests if r['mode']in ('main','noactiv','quadratic','colored','annual','strict','native','offset')]
    physical=fit['mass']<=10. and fit['mass']>0. and not fit['aliases']
    ctrl_ok=ctrl['z']>=3 and .35<=ctrl['ratio']<=1.9
    by=[r for r in diagnostics if r['selection']in ('HIRES','HARPS','ESPRESSO')];replicate=len(by)>=2 and min(r['z']for r in by)>0. and min(r['alignment']for r in by)>0.
    coherent_ok=min(t['z']for t in stable)>=2. and all(x['amplitude']>0 for x in diagnostics)
    act=any(z['p_fixed']<.01/max(1,len(signals))for z in signals)
    trial=pvals[7]<.01 and pvals[30]<.05 and fit['raw_z']>=4.5
    gate=dict(id=key,P=q,K=fit['A'],mass=fit['mass'],z=fit['raw_z'],p7=pvals[7],p30=pvals[30],p90=pvals[90],prior=fit['aliases'],control=ctrl['z'],trial=int(trial),physical=int(physical),control_ok=int(ctrl_ok),instruments=int(replicate),stable=int(coherent_ok),activity=int(act),advance=int(trial and physical and ctrl_ok and replicate and coherent_ok and not act))
    return dict(peaks=candidates,bootstrap=boot,controls=[ctrl],coherence=diagnostics,indicators=signals,inject=injected,tests=tests,audit=details,gates=[gate])
def summary(code,dest):
    D=check_outputs(code,'discovery');out=defaultdict(list)
    for k in (ID1,ID2):
        z=search(D,k)
        for name,rows in z.items():out[name].extend(rows)
        print(z['gates'],flush=True)
    dest.mkdir(exist_ok=False)
    for name,rows in out.items():
        if rows:write(dest/(name+'.csv'),rows)
def fake():
    src=defaultdict(list);gen=np.random.default_rng(591)
    for k in (ID1,ID2):
        for r in expected(k).values():
            src['new25'].append(dict(id=k,**{x:r[x]for x in TIMES.split()}))
    for bank in CAL:
        uid='recno'if bank=='rvbank'else'spectrum_id';sel={r['uid']for r in tags(bank)}
        src[bank].extend(r.copy()for r in read(DATES/(bank+'.csv'))if r[uid]in sel)
    for bank,tbl in src.items():
        for r in tbl:
            key=r['id'];p=57.304 if key==ID1 else 99.713;t=num(r['BJD'])if 'BJD'in r else num(r['rjd'])+2400000.
            y=4.8*np.cos(2*np.pi*(t-REF)/p-.5)-CONTROL[key]*np.sin(2*np.pi*(t-B0[key])/INNER[key])+gen.normal(0,.65)
            scale=1000. if bank=='new25'else 1.
            for x in (VEL.split()[len(TIMES.split()):]if bank=='new25'else CAL[bank][1].split()):r[x]=str(gen.normal())
            for v in {'new25':['RVcor','RV'],'rvbank':['DRVmlcnzp','RVdrsnzp','DRVmlc'],'daceB':['rv']}[bank]:
                r[v]=str(y/scale);r['rv_err'if v=='rv'else'e_'+v]=str(1./scale)
            r.update(drs_qc='True',RVflag='0',Flag='0',source_product_file_rootname='test_POSTDRS_A.fits')
    return src
def self_test():
    D=fake();log={}
    for k,t in [(ID1,57.304),(ID2,99.713)]:
        o=search(D,k,True);g=o['gates'][0];s=o['controls'][0]
        if abs(g['P']/t-1.)>.003 or abs(s['z']+s['negative'])>1.e-7:raise ValueError('synthetic check')
        log[k]=dict(target=t,found=g['P'],known_z=s['z'],neg=s['negative'],positive=s['amplitude'],n=o['peaks'][0]['n'],columns=len(o['tests']))
    return log
if __name__=='__main__':
    import sys
    if sys.argv[1]=='example':print(self_test())
    else:summary(sys.argv[1],HXR/'result')
