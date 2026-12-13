"""Review the strongest events of both signs using only discovery data."""
from profile_events import *
from harmonics import extra_events
import argparse
from select_stars import sha
def key(r):
    x=f'{int(r.tic)}_{r.sign}_{r.P:.10f}_{r.T:.8f}_{r.D:.8f}_{r.raw_sha256[:9]}'
    return x
def assess(parts,row,s):
    k=key(row)
    fn=s/(k+'.json')
    if fn.exists():return json.loads(fn.read_text())
    rr=extract(parts,row.P,row.T,row.D*1.12)
    qa=extract(parts,row.P,row.T,row.D*1.18,deg=2,bound=2.1,channels=('pdc',))
    out={k+'_'+field:val for k,records,name in [('p',rr,'pdc'),('s',rr,'sap'),('q',qa,'pdc')]for field,val in measure(records,name,row.sign).items()}
    if out:
        u=extra_events(parts,row.P,row.T,row.D,row.sign)
        out.update({k:v for k,v in u.items() if k!='allrot'})
    save(fn,json.dumps(out).encode())
    return out
def rate(x):
    if not len(x):return x
    x=x.copy().fillna(0)
    # Heuristic prioritization only. Channels share photons, their scores cannot be added in quadrature.
    x['consistency']=np.minimum(x.z,np.maximum(x.p_z,x.q_z))
    x['agreement']=np.minimum(x.s_z,x.p_z)
    x['harmonic']=(x.extra_z>5.2)|((x.extra_z>3.5)&(x.amp>1.)&(x.rot_n>=2))
    x['sensitive']=(x.p_z>=x.q_z*1.7+.9)|(x.s_z<.5*x.p_z-1)
    x['rating']=.39*np.minimum(x.z,x.p_z)+.2*x.p_drop+.21*np.minimum(x.agreement,x.z)+.2*np.minimum(x.q_z,x.z)-.36*np.maximum(x.opp.clip(0,14)-6,0)-.55*np.maximum(np.sqrt(x.p_chi)-1.35,0)-.35*np.maximum(x.p_rms-1.4,0)-.47*np.maximum(-x.p_worst-1.3,0)-.6*(x.p_n<3)-np.minimum(8.,np.maximum(x.extra_z-3.55,0)*1.5)-.38*(x.p_peak>9)-.8*(x.p_peak>25)-.47*x.sensitive
    return x.sort_values(['rating','tic'],ascending=[False,True])
def selected(d):
    # Inclusive second pass for weak triggers with multiple visits and HZ-compatible size.
    cuts=(d.group!='control')&d.plausible&(d.sectors>=2)&(d['rank']<=4)
    ok=((d.kind=='multi')&((d.strength>5.95)|((d.strength>5.45)&(d['rank']==1)&(d.n2>=3))))|((d.kind=='two')&(d.strength>6.35))
    return d[cuts&ok].copy()
def review(maxn=None):
    d=candidates();pool=selected(d)
    print('stars',d.tic.nunique(),'peaks',len(d),'selected',len(pool),'stars',pool.tic.nunique(),flush=True)
    s=OUT/'event_v2';s.mkdir(exist_ok=True)
    rows=[];new=0
    for t,r in pool.groupby('tic',sort=False):
        data=None
        for u in r.itertuples(index=False):
            already=(s/(key(u)+'.json')).is_file()
            if not already:
                if maxn and new>=maxn:continue
                if data is None:
                    assert sha(path(t))==u.raw_sha256
                    data=list(unpack(t))
                new+=1
            a=assess(data,u,s)
            if a:rows.append({**u._asdict(),**a})
            if not already and (new%200==0):print('processed',len(rows),'new',new,flush=True)
    x=rate(pd.DataFrame(rows))
    if not len(x):return
    x.to_csv(OUT/'ranking.csv',index=False)
    print('unique',x.tic.nunique(),'harmonic',sum(x.harmonic),'sensitive',sum(x.sensitive),'new',new)
    for sg in [1,-1]:
        w=x[(x.sign==sg)&~x.harmonic&(x.p_n>=2)&(x.s_z>=3.)&(x.p_rms<1.8)&x.rp.between(.33,2.65)]
        print('sign',sg,'n',len(w),'rated>7',sum(w.rating>=7.))
        fields='tic P rp flux dr z opp p_n p_z q_z s_z p_drop p_worst p_chi p_rms extra_z rating'.split()
        print(w.drop_duplicates('tic')[fields].head(15 if sg>0 else 5).round(3).to_string(index=False))
if __name__=='__main__':
    review(int(sys.argv[1])if len(sys.argv)>1 else None)
