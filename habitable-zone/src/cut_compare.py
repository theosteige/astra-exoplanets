"""Discovery test of unchanged image forecasts and conditional parameter draws."""
from cut_train import *
from mixed_review import spec,events,measure,mad
from local_clock import blocks,loglike,logsumexp
def tested(data,pred,sign=None):
    p=pred['period'];b=pred['btjd'];tau=pred['hours']/24.
    sg=pred['sign']if sign is None else sign
    rows=events(data,p,b,tau,quad=False)
    summ=[]
    for label in ['p','s']:
        r=measure(rows,label,sg)
        if not r:continue
        a=abs(pred['depth_ppm'])/r['err']
        summ.append(dict(beam=label,depth_ppm=r['depth']*sg,err=r['err'],expected_snr=a,z=r['z'],chi=r['chi'],drop=r['drop'],n=r['n'],log_ratio=a*r['z']-.5*a**2))
    return summ,rows
def posterior(data,draws,column=2):
    b,p,dh,ing,dep=np.median(draws,axis=0)
    tau=dh/24.;U=np.zeros(len(draws));affected=[]
    for a in data:
        m,t,*_=a;flux=a[column];exp=a[4]/86400
        if len(t)<10:continue
        cad=float(np.median(exp));white=max(1.e-6,mad(np.diff(flux))*.707)
        for j in range(int(np.ceil((t.min()-b-.5*tau)/p)),int(np.floor((t.max()-b+.5*tau)/p))+1):
            center=b+j*p;local=abs(t-center)<3.22*tau;f=flux[local];tt=t[local]
            if len(f)<10:continue
            stable=abs(tt-center)>.74*tau
            ok=stable[:-1]&stable[1:]&(np.diff(tt)<1.4*cad)
            diff=np.diff(f)
            sigma=max(.82*white,mad(diff[ok]if sum(ok)>=6 else diff)*.7071)
            v=blocks(tt,f,np.full_like(f,sigma),exp[local]/cad,center,tau,cad)
            if not v:continue
            v.update(cycle=j,tc=center)
            marginal=loglike(draws,v);U+=marginal
            affected.append(dict(sector=int(m['SECTOR']),cycle=j,center=float(center),coverage=v['coverage'],marginal_log_ratio=float(logsumexp(marginal)-np.log(len(U))),timing_90_min=np.quantile((draws[:,0]+draws[:,1]*j-center)*1440,[.05,.95]).tolist()))
    return dict(events=affected,log_ratio=float(logsumexp(U)-np.log(len(U)))if affected else None,median_depth=float(dep))
def run(folder,tics):
    root,tasks=authorize(folder,tics)
    led=json.loads((root/'cut_inputs.json').read_text())
    for h in led:assert any(all(h[k]==v for k,v in a.items())for a in tasks)
    tr=json.loads((root/'triggers.json').read_bytes())['trials']
    rows=[];summary=[];post=[]
    for trial in tr:
        tic=trial['tic']
        if tic not in tics:continue
        data=loadall(root,tic);parts=spec(data)
        for name in ['selected','bright']:
            pred=trial.get(name)
            if not pred:continue
            o,q=tested(parts,pred)
            for record in o:summary.append(dict(tic=tic,clock=name,**record))
            for record in q:rows.append(dict(tic=tic,clock=name,**record))
            print(tic,name,[(v['beam'],v['n'],round(v['depth_ppm']),round(v['err']),round(v['z'],2),round(v['log_ratio'],2))for v in o],flush=True)
        drawpath=root/str(tic)/'draws.csv'
        if drawpath.is_file():
            draws=pd.read_csv(drawpath).to_numpy()
            for i,beam in [(2,'p'),(3,'s')]:
                p=posterior(data,draws,i)
                print(tic,beam,'posterior',len(p['events']),p['log_ratio'],flush=True)
                post.append(dict(tic=tic,beam=beam,sha_draws=sha(drawpath),**p))
    pd.DataFrame(rows).to_csv(root/'cut_events.csv',index=False)
    pd.DataFrame(summary).to_csv(root/'cut_scores.csv',index=False)
    (root/'cut_posterior.json').write_text(json.dumps(post,indent=2)+'\n')
if __name__=='__main__':run(sys.argv[1],set(map(int,sys.argv[2:])))
