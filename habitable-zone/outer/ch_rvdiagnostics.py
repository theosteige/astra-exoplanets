"""Diagnostics performed after the preregistered null result. No test rules or outcome are revised."""
from ch_rvcore import T,G,KNOWN,numbers,template,fit,analyze
from ch_rvread import read,R,check,put,encode,now
from ch_inventory import write
from pathlib import Path
import math,json,sys
import numpy as np
from scipy.optimize import minimize_scalar
def eccentric(t):
    # Lacedelli et al. 2026 A&A 705 A260 Table 3. Inferior conjunction for an edge-on orbit.
    e=.58;w=np.deg2rad(-169.);p,t0=KNOWN[T];f0=np.pi/2.-w
    E0=2*np.arctan2(np.sqrt(1-e)*np.sin(f0/2),np.sqrt(1+e)*np.cos(f0/2))
    M=E0-e*np.sin(E0)+2*np.pi*(t-t0)/p
    E=M.copy()
    for j in range(14):E-=(E-e*np.sin(E)-M)/(1.-e*np.cos(E))
    f=2*np.arctan2(np.sqrt(1.+e)*np.sin(E/2),np.sqrt(1.-e)*np.cos(E/2))
    return np.cos(f+w)+e*np.cos(w)
def control(rows,activity):
    night=numbers(rows)
    t,y,s=np.array([x[1:4] for x in night]).T
    group=np.array([x[0]for x in night])
    cols=[]
    for g in sorted(set(group)):
        k=group==g;y[k]-=np.median(y[k]);cols.append(k.astype(float))
    cols.append((t-t.mean())/np.ptp(t))
    if activity:cols.extend(fn(2*j*np.pi*t/45.9)for j in (1,2)for fn in (np.sin,np.cos))
    X=np.column_stack(cols+[eccentric(t),template(T,t)])
    def loss(logj,full=False):
        w=1./(s*s+np.exp(2*logj))
        A=X.T@(X*w[:,None]);B=np.linalg.inv(A);q=B@(X.T@(y*w))
        if full:return dict(nights=len(t),k_b=q[-2],se_b=np.sqrt(B[-2,-2]),k_other=q[-1],se_other=np.sqrt(B[-1,-1]),jitter=np.exp(logj))
        return np.sum(w*(y-X@q)**2)-np.log(w).sum()+np.linalg.slogdet(A)[1]
    u=minimize_scalar(loss,bounds=(-5.,math.log(150.)),method='bounded')
    return loss(u.x,True)
def generate():
    out=R/'out';a=list(read(out/'rows.csv'));v=list(read(out/'vizier.csv'))
    sets={'ESPRESSO_VIZIER':v,'ESPRESSO_CCF':[x for x in a if x['source']=='ESO_ESPRESSO']}
    if (out/'new_harps.csv').exists():sets['ESPRESSO_PLUS_NEW_HARPS']=v+list(read(out/'new_harps.csv'))
    result=dict(post_hoc=True,control_source='https://doi.org/10.1051/0004-6361/202557304',control_elements=dict(p=KNOWN[T][0],epoch=KNOWN[T][1],e=.58,omega_deg=-169.),tests=[])
    for label,rows in sets.items():
        for activity in [False,True]:
            r=control(rows,activity)
            result['tests'].append(dict(label=label,activity=activity,**r))
            print(label,activity,*[round(float(r[k]),3)for k in ('k_b','se_b','k_other','se_other')])
    old=[x for x in a if x['source']in ('CLS_br','HARPS_br')]
    q=[x for x in old if float(x['err'])<=8.]
    result.update(omitted=[dict(key=x['key'],group=x['group'],bjd=x['bjd'],err_ms=x['err'],rv_ms=x['rv'])for x in old if x not in q],quality=analyze(G,q,'GJ160_BULK_QUALITY_DIAGNOSTIC'))
    g=result['quality']['models']['base'];print('GJ160',len(old)-len(q),'omitted',round(g['k_ms'],3),round(g['err_ms'],3),round(g['z'],3))
    return result
if __name__=='__main__':
    check(sys.argv[1]);out=R/'out/posthoc.json'
    if out.is_file():raise FileExistsError(out)
    put(out,encode(generate()))
