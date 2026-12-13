"""Discovery-only local-baseline and data-gap stress tests at fixed proposed events."""
from kb_series import star,load,roster,K,Row,original,read,digest
from kb_inventory import write
from common import phase,mad
from kb_fetch import tess_base
import triage,numpy as np,math,json
def local(z,mid,d,degree=1,extent=2.05):
    t,y,cad,wn=z
    k=abs(t-mid)<extent*d
    x=(t[k]-mid)/d;b=y[k];b=b-np.median(b)if len(b)else b
    if len(b)<8 or (abs(x)<.5).sum()<2 or min(sum(x>.55),sum(x<-.55))<2:return (math.nan,math.nan,math.nan)
    w=np.hypot(.135,cad/d)
    shape=np.clip((.435+.5*w-abs(x))/w,0.,1.)
    design=np.c_[np.stack([x**j for j in range(degree+1)],axis=1),-shape]
    pars=np.linalg.lstsq(design,b,rcond=None)[0]
    sig=max(mad(b-design@pars),wn)*math.sqrt(max(np.linalg.pinv(design.T@design)[-1,-1],0.))
    return float(pars[-1]),float(sig),float(max(np.diff(t[k]))*24.)
def trials():
    for root in ('guided','discovery'):
        for f in sorted((K/root).glob('*.json')):
            for ix,x in enumerate(json.loads(f.read_bytes())['screen']):
                if x['sign']<0:continue
                if x['pass_screen'] or (x['ntest'] and not x['tied'] and x['rank']>=3.7 and x['rr']<=2.85):yield root,ix,x
def stress():
    out=[]
    for root,ix,x in trials():
        e=x['epic'];h=star(e);sff,pdc,tes,raw,prov=load(e)
        for obs in json.loads(x['details']):
            sec=obs['sec'];m=obs['btjd'];d=x['hours']/24.
            seq=[('sff',sff),('pdc',pdc)]if sec>=200 else [('detrended',tes),('aperture',raw)]
            for label,z in seq:
                if sec not in z:continue
                t=z[sec][0];dist=min((abs(math.remainder(m-a.e,a.p))*24 for a in original()[e]),default=None)
                row=dict(epic=e,host=h.host,search=root,idx=ix,role=label,sector=sec,p=x['p'],hours=x['hours'],mid=m,bjd=m+2457000.,nearest_known_hours=dist,n_in=sum(abs(t-m)<d*.5),minwing=min(sum((t-m<-.55*d)&(t-m>-2*d)),sum((t-m>.55*d)&(t-m<2*d))))
                for degree,extent,name in [(1,2.05,'linear'),(2,2.05,'quad'),(2,3.5,'wide'),(3,3.5,'cubic'),(1,1.35,'narrow')]:
                    dep,sig,gap=local(z[sec],m,d,degree,extent)
                    row[name]=dep;row[name+'_noise']=sig
                    if name=='linear':row['gap_hours']=gap
                out.append(row)
    write('stress.csv',out)
    for r in out:
        if r['epic'] not in (249622103,210423938,211390903,212012119,212460519):continue
        print(r['epic'],round(r['p'],3),round(r['mid'],4),r['role'],r['n_in'],r['minwing'],round(r['gap_hours'],2),[round(r[k],1)for k in ('linear','quad','wide','cubic','narrow')],flush=True)
def common():
    a=[]
    for (t,s),r in roster()[2].items():
        if s!=91:continue
        e=int(r['epic'])
        sff,pdc,tes,raw,prov=load(e)
        for mid in (3781.3746,3782.0015):
            for label,seq in [('detrended',tes),('aperture',raw)]:
                if s not in seq:continue
                z=seq[s];v=triage.window(z,mid,5.5/24.)
                if v is None:continue
                C=v[0];grid=np.linspace(-3200.,3200.,321);ll=triage.delta(C,grid);j=np.argmax(ll)
                a.append(dict(epic=e,tic=t,sector=s,cam=r['camera'],ccd=r['ccd'],mode=label,mid=mid,depth=grid[j],z=np.sign(grid[j])*np.sqrt(2*max(0,ll[j]))))
    if a:write('sector91.csv',a)
if __name__=='__main__':stress();common()
