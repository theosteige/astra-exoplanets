"""Search independent K2 epochs for transit-shaped events, preserving singletons and both signs."""
from kb_series import star, load, roster, reference, K
from kb_fetch import now, put, check_space, order
from search import kernel
from deep_scan import trend
from triage import window,delta
from scipy.ndimage import maximum_filter1d
from scipy.special import softmax
import numpy as np
import json,sys,math,time
PERDAY=144
def map_one(seq,s,d):
    t,y,cad,wn=seq
    i=math.ceil(t[0]*PERDAY);j=math.floor(t[-1]*PERDAY)
    x=np.zeros((j-i+1,4),dtype='f4')
    st=kernel().maps(t.ctypes.data,y.ctypes.data,len(t),d,cad,s,i,j,i,PERDAY,x.ctypes.data,wn,2.15)
    return i,x,st
def jointmap(seq,pdc,s,d):
    i,a,wa=map_one(seq,s,d);j,b,wb=map_one(pdc,s,d)
    lo=max(i,j);hi=min(i+len(a),j+len(b))
    if hi<=lo or min(wa,wb)<=0:return
    return lo,a[lo-i:hi-i],b[lo-j:hi-j]
def propose(h,s,sff,pdc):
    top=[];lo=max(h.pmin,5.);hi=min(h.pmax,215.)
    scale=h.tau*np.cbrt(np.sqrt(lo*hi));a=trend(sff,scale);b=trend(pdc,scale)
    cap=1.e6*(3.1/(109.08*h.rad))**2
    for hrs in (1.20,1.49,1.85,2.30,2.86,3.56,4.43,5.50,6.85,8.52,10.60):
        d=hrs/24.;pl=max(lo,(d/(h.tau*1.31))**3);ph=min(hi,(d/(h.tau*.43))**3)
        if ph<=pl:continue
        pair=jointmap(a,b,s,d)
        if not pair:continue
        i,A,B=pair
        cover=np.minimum(A[:,2],B[:,2])
        for sign in (1.,-1.):
            q=np.minimum(A[:,0]*sign,B[:,0]*sign)
            k=np.flatnonzero((q>=3.)&(cover>.57)&(q==maximum_filter1d(q,int(max(2,.8*d*PERDAY))*2+1)))
            for j in k:
                y1=sign*A[j,0]/A[j,1];y2=sign*B[j,0]/B[j,1]
                if min(y1,y2)>cap or max(y1,y2)>2.6*cap:continue
                cent=(i+j)/PERDAY
                top.append(dict(epic=h.epic,tic=h.tic,kind=s,sign=sign,mid=cent,hours=hrs,pl=pl,ph=ph,cover=float(cover[j]),zs=float(A[j,0]*sign),zp=float(B[j,0]*sign),ds=float(y1),dp=float(y2),weak=float(q[j])))
    seen={1.:[],-1.:[]}
    for x in sorted(top,key=lambda k:-k['weak']):
        seen0=seen[x['sign']]
        if len(seen0)>=12 or any(abs(x['mid']-y['mid'])*24.<.65*max(x['hours'],y['hours'])for y in seen0):continue
        seen0.append(x)
        width=x['hours']/24.
        for name,seq in [('s',sff),('p',pdc)]:
            v=window(seq,x['mid'],width)
            if v is None:break
            C,cover,wing,wn,cad=v;grid=np.linspace(-2.65,2.65,213)*x['sign']*x['d'+name]
            ll=delta(C,grid);j=np.argmax(ll);w=softmax(ll)
            x[name+'_z']=float(np.sqrt(2.*max(ll[j],0.))*np.sign(grid[j]*x['sign']))
            x[name+'_d']=float(grid[j]*x['sign']);x[name+'_sd']=float(np.sqrt(w@(grid-w@grid)**2))
            x[name+'_wing']=float(wing);x[name+'_cover']=float(cover)
        else:
            x['floor']=min(x['s_z'],x['p_z'])
            x['depth']=math.sqrt(max(0,x['s_d']*x['p_d']))
            x['rp']=109.08*h.rad*math.sqrt(x['depth']*1.e-6)
            x['prior']=sorted(set(label for p,epoch,label in reference()[0][h.epic] if math.isfinite(epoch)and abs(math.remainder(x['mid']-epoch,p))<.65*width))
            x['use']=bool(x['floor']>=3.20 and min(x['s_wing'],x['p_wing'])>.15 and min(x['s_cover'],x['p_cover'])>=.55 and .2<x['rp']<=2.70 and .38<x['s_d']/max(1.,x['p_d'])<2.65)
            yield x
def inspect(e):
    h=star(e);sff,pdc,_,_,_=load(e,onlyk=True)
    return [x for s in sorted(sff.keys()&pdc.keys())for x in propose(h,s,sff[s],pdc[s])]
def run(start,stop):
    assert not (K/'prospective/freeze.json').exists()
    begin=time.monotonic();num=0;tested=0
    for j,e in enumerate(order()[start:stop],start):
        dst=K/'anchors'/f'{e}.json'
        if dst.exists():continue
        try:data=inspect(e)
        except FileNotFoundError as ex:print('missing',e,ex,flush=True);continue
        check_space();put(dst,json.dumps(dict(epic=e,rows=data),sort_keys=True,allow_nan=False).encode())
        num+=len(data);tested+=sum(x['use']for x in data)
        if j%20==0 or j+1==stop:print(j,round(time.monotonic()-begin,1),num,tested,flush=True)
if __name__=='__main__':run(*map(int,sys.argv[1:]))
