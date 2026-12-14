"""Stress the highest signed clocks at frozen discovery-grid phases."""
from co_sweep import *
def select():
    result=[]
    for sign in [1,-1]:
        for r in read(O/'best.csv'):
            if int(r['sign'])!=sign:continue
            p,t,x=[float(r[k])for k in ['period','warp_epoch_btjd','scale']]
            if any(sign==q[0]and abs(p/q[1]-1.)<.001 and abs(math.remainder(t-q[2],p))<.45 for q in result):continue
            result.append((sign,p,t,r))
            if sum(q[0]==sign for q in result)==8:break
    return result
def epochs(pieces,r,mult,ch):
    w=mult*float(r['width']);scale=float(r['scale'])
    p=float(r['period']);e=float(r['warp_epoch_btjd']);sign=int(r['sign'])
    points=[]
    for b in pieces:
        lo=b.t[0];hi=b.t[-1];n=np.arange(math.floor((lo-e)/p)-1,math.ceil((hi-e)/p)+2)
        axis=e+n*p;t=axis+scale*wave(axis)/MIN;t=axis+scale*wave(t)/MIN
        for cyc,center in zip(n,t):
            if not lo<center<hi:continue
            sample=np.r_[center,np.arange(lo,hi,BIN/MIN)]
            vals,f=project_grid(b,sample,w,ch)
            v,s=vals[0]
            if s<=0.:continue
            points.append(dict(cycle=cyc,sec=b.sec,center=center,u=v,weight=s,depth=v/s,err=1./np.sqrt(s),z=sign*v/np.sqrt(s),red=f))
    return points
def run():
    raw=source();base=corrected(raw);wider=corrected(raw,mask=202.)
    summary=[];obs=[]
    for h,(sign,p,t,r)in enumerate(select()):
        for ch,mult,b in [('y',1.,base),('s',1.,base),('y',.83,base),('y',1.17,base),('y',1.,wider)]:
            points=epochs(b,r,mult,ch)
            if len(points)<2:continue
            key='wide_mask'if b is wider else ('pdc'if ch=='y'else'sap')+'_'+str(mult)
            if key=='pdc_1.0':obs.extend(dict(rank=h,**z)for z in points)
            u=np.array([z['u']for z in points]);v=np.array([z['weight']for z in points])
            z=sign*u.sum()/np.sqrt(v.sum());loo=sign*(u.sum()-u)/np.sqrt(v.sum()-v)
            par=[float(np.sum(u[i::2]))for i in [0,1]]
            depth=lambda idx:u[idx].sum()/v[idx].sum()
            odd=np.array([q['cycle']%2==1 for q in points]);oddz=(depth(odd)-depth(~odd))/np.sqrt(1./v[odd].sum()+1./v[~odd].sum())if any(odd)and not all(odd)else ''
            q=dict(rank=h,period=p,epoch=t,sign=sign,source=key,width=float(r['width'])*mult,scale=r['scale'],z=z,loo=min(loo),n=len(v),support=sum(sign*u>0.),oddz=oddz,depth=u.sum()/v.sum(),err=1./np.sqrt(v.sum()))
            summary.append(q)
            if h in [0,1,8]:print(h,key,len(v),round(z,3),round(min(loo),3),round(float(oddz or 0.),2),int(q['support']),flush=True)
    write(O/'check.csv',summary);write(O/'events.csv',obs)
if __name__=='__main__':run()
