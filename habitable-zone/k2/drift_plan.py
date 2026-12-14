"""Select a disjoint return sample from existing metadata and lock catalog and discovery masks."""
from pathlib import Path
import sys,json,gzip
import numpy as np
import pandas as pd
from scipy.stats import qmc
from scipy.special import ndtri
from drift_inventory import PLAN,OUT,D,A,TMP,read,emit,sha
from drift_static import EXTRA
from check_products import address


CAL={5:(2308.,2380.),18:(3419.5,3468.5),16:(3263.,3341.)}
PRIOR={'coherent/leaders.csv':('p','first','d'),
       'coherent/apertures/screen.csv':('p','tc','d'),
       'pdc_triage/events.csv':(None,'tc',None),
       'reseed/leaders.csv':('period','first','duration')}


def power(r):
    u=qmc.Sobol(6,scramble=True,seed=1850000000+int(r.epic)).random_base2(13)
    a=max(4.,1.015*r.prv);b=min(96.,.985*r.pem)
    if b<=a:return {'epic':r.epic,'prob25':0.,'prob16':0.,'prob10':0.}
    p=a*(b/a)**u[:,0];e=p*u[:,1]
    d=1.815*r.r*(p/r.mass)**(1./3.)*np.sqrt(1.-(.94*u[:,2])**2)
    q=(1.e6/(109.076*r.r)**2)/r.noise_proxy/(1.+(r.blend if np.isfinite(r.blend)else .05))
    single=q*np.sqrt(d/.49*.69)*np.exp(-.32*ndtri(u[:,3]))
    def count(c):
        inside=CAL[c]
        return np.maximum(0.,1.+np.floor((inside[1]-e-d/48.)/p)-np.ceil((inside[0]-e+d/48.)/p))
    n1,n2,n3=(count(c)for c in (5,18,16))
    z1=single*np.sqrt(n1)*np.exp(-.18*ndtri(u[:,4]))
    z2=single*np.sqrt(n2)*np.exp(-.22*ndtri(u[:,5]))
    z3=single*np.sqrt(n3)*.88
    needed=np.maximum.reduce([8./np.maximum(.0001,np.hypot(z1,z2)),3./np.maximum(.0001,z1),
                              3./np.maximum(.0001,z2),4./np.maximum(.0001,z3)])
    both=(n1*n2*n3)>0.
    data=dict(epic=r.epic,p_lo=a,p_hi=b,f_both=np.mean(both),f_multiple=np.mean(both&((n1+n2)>=3)),
              f_return=np.mean(n3>=1),f_two_returns=np.mean(n3>=2))
    for rad in (1.,1.6,2.,2.5):
        data['prob'+str(int(rad*10))]=np.mean(needed<=rad**2)
        data['multi'+str(int(rad*10))]=np.mean((needed<=rad**2)&(n1+n2>=3))
    return data


def allocate():
    q=read(PLAN/'static.csv')
    q=q[q.selected].copy();assert len(q)==73
    probs=pd.DataFrame([power(r)for r in q.itertuples()])
    q=q.merge(probs,on='epic',validate='one_to_one')
    selected=q[(q.prob25>=.035)|(q.prob16>=.006)|q.exception].copy()
    selected['role']=np.select([selected.exception,selected.prob16>=.35,selected.prob16>=.1],
                    ['known_inner','primary','secondary'],default='low_power')
    selected['external_use']='forbidden'
    selected['c16_role']='reserved'
    selected['campaigns']='5 18'
    fields=('epic tid Gaia source_id tm_name ra16 dec16 pmra pmdec ra175 dec175 pmra4 pmdec4 '
            'campaigns role external_use c16_role C16_sep campaigns_sep all_guards all_guards_sep '
            't r mass lum prv prg pmg pem dur_h mag tmag blend snr1 nearest ruwe ipd plx eplx '
            'p_lo p_hi prob10 prob16 prob20 prob25 multi16 multi25 f_both f_multiple f_return f_two_returns').split()
    x=selected[fields].sort_values(['role','epic']).reset_index(drop=True)
    controls=read(D/'sample.csv')
    c=controls[controls.control.notna()].copy()
    c=c.rename(columns={'train':'campaigns'})
    c['role']='control';c['external_use']='forbidden';c['c16_role']='forbidden'
    c=c[['epic','tid','Gaia','tm_name','campaigns','role','control','external_use','c16_role',
         'r','mass','t','lum','prv','prg','pmg','pem','dur_h','mag']]
    assert len(c)==12 and sum(len(a.split())for a in c.campaigns)==14
    print('Selected',len(x),'controls',len(c))
    print(x.groupby('role')[['r','prob16','prob25','C16_sep']].agg(['count','median']).round(3))
    print(x[x.role=='known_inner'][['epic','r','prv','prob16','prob25','C16_sep']])
    print('C16',x.C16_sep.min(),'all K2',x.campaigns_sep.min(),'other',x[~x.epic.isin(EXTRA)].all_guards_sep.min())
    return x,c,probs


def blocked(x,c):
    clocks=[]
    for name,(p,e,d)in PRIOR.items():
        src=read(Path('findings')/name)
        for v in src[src.epic.isin(x.epic)].to_dict('records'):
            clocks.append(dict(epic=v['epic'],source=name,period=v[p]if p else np.nan,epoch=v[e],
                    duration=v[d]if d else .125,sign=v['sign'],role='previous_screen'))
    h=read(D/'history.csv')
    m=h[h.epic.isin(set(x.epic)|set(c.epic))].copy()
    assert set(m.epic)==set(EXTRA)|set(c.epic)
    for v in m.itertuples():
        if not (np.isfinite(v.pl_orbper)and np.isfinite(v.pl_tranmid)):continue
        z=x if v.epic in EXTRA else c
        r,=z[z.epic==v.epic].itertuples()
        dur=v.pl_trandur/24. if np.isfinite(v.pl_trandur)and v.pl_trandur>0. else 1.815*r.r*(v.pl_orbper/r.mass)**(1./3.)/24.
        clocks.append(dict(epic=v.epic,source=v.pl_name,period=v.pl_orbper,epoch=v.pl_tranmid-2454833.,
                        duration=dur,sign=1,role='catalog',default=v.default_flag))
    a=pd.DataFrame(clocks)
    assert np.isfinite(a.epoch).all()and (a.duration>0.).all()
    print('Prior masks',a.groupby('role').size().to_dict(),a.epic.nunique())
    return a


def products(x,c):
    info=read(D/'pdc_inputs.csv').set_index(['epic','code'])
    sample=read(D/'sample.csv').set_index('epic')
    rows=[]
    for s in pd.concat([x,c],ignore_index=True).itertuples():
        assert s.campaigns==sample.loc[s.epic,'train']
        for code in map(int,s.campaigns.split()):
            assert code!=16
            p=A/'pdc'/f'{s.epic}_c{code}.npz'
            meta=json.loads(p.with_suffix('.json').read_bytes())
            z=info.loc[s.epic,code]
            assert meta['url']==address(int(s.epic),code,'mast')and meta['sha256']==z.sha256
            assert meta['channel']==z.channel and len(meta['npz'])==64 and p.exists()
            rows.append(dict(epic=s.epic,campaign=code,role=s.role,url=meta['url'],sha256=z.sha256,
                             bytes=meta['size'],processed=meta['npz'],channel=z.channel,n=z.n,first=meta['utc']))
    return pd.DataFrame(rows)


def run(commit=False):
    x,c,g=allocate();m=blocked(x,c);q=products(x,c)
    print('Receipts',len(q),flush=True)
    for k,v in [('sample',x),('controls',c),('power',g),('windows',m),('products',q)]:
        if commit:emit(PLAN/(k+'.csv'),v)
        else:v.to_csv(TMP/(k+'.csv'),index=False,float_format='%.14g')


if __name__=='__main__':run('--save'in sys.argv)
