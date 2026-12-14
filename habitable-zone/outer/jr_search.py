"""Execute the registered JR analysis on a fixed, disjoint discovery selection."""
from jr_diagnostics import *
SCANS=('controls','peaks','stress','parts','leave_one','aliases','competitors','activity','injections','comparison','selection')
def compute(x,old=None,rep=NREP):
    p=scan_grid(x.t);v=checks(x);ctrl=controls_gate(v);null=randomnull(x,p,rep)
    if old:
        y,common,comp=apero(x,old);ext=(y,common)
    else:comp=[dict(n=0,synthetic=1)];ext=None
    rows={k:[]for k in SCANS};rows.update(controls=v,injections=mc_geometry(x,p),comparison=comp,random=null)
    for mode in PRIMARY:
        a=make(x,mode);scan=power(a,paired_basis(a,p));candidates=peak_list(p,scan,x.t)
        for rank,i in enumerate(candidates,1):
            q=estimate(a,p[i])
            if abs(q['Q']-scan[i])>1.e-6:raise ValueError('periodogram')
            z=pvalues(null,q['Q']);prior=aliases(x,q);why=','.join(sorted(set(t['source']for t in prior if t['veto'])))
            row=dict(track=mode,rank=rank,frequency_index=i,grid=len(p),**q,**z,pmax=max(z.values()),prior=why,projected=possible(q,x))
            rows['peaks'].append(row)
            if prior:rows['aliases'].extend(dict(track=mode,rank=rank,P=q['P'],**s)for s in prior)
    ordered=sorted(rows['peaks'],key=lambda x:-x['Q'])
    # Distinct clock maxima, with and without publication components. Neither track gets its own alpha.
    probes=[]
    for peak in ordered:
        if any(abs(1/peak['P']-1/z['P'])*np.ptp(x.t)<.70 for z in probes):continue
        probes.append(peak)
        if len(probes)>=6:break
    for i,pk in enumerate(probes):
        h=dict(index=i,track=pk['track'],rank=pk['rank'],primary_P=pk['P'])
        st,part,ld=stability(x,pk,ext)
        proxy=sensor(x,pk);others=companions(x,pk)
        for k,obs in [('stress',st),('parts',part),('leave_one',ld),('activity',proxy),('competitors',others)]:
            rows[k].extend(dict(**h,**q)for q in obs)
        z={q['mode']:q['z']for q in st};u={q['part']:q['z']for q in part};trigger=[]
        if not ctrl:trigger.append('sign_control')
        if pk['prior']:trigger.append('published_or_window')
        if pk['msini']>10.:trigger.append('mass')
        if pk['P']>39.514 or pk['P']<9.26671:trigger.append('HZ')
        if min(z[k]for k in ('wapiti','plain','activity','magnetic','annual','seasons','red7','red28','shorter','longer'))<2.5:trigger.append('sensitivity')
        if min(z.get(k,0.)for k in ('apero','subtract_common'))<2.:trigger.append('reduction')
        if min(u[k]for k in ('early','late','odd','even'))<.5:trigger.append('partition')
        if min(q['z']for q in ld)<3.:trigger.append('single_night')
        if max(s['Q']for s in proxy)>=max(3.8,.9*pk['Q']):trigger.append('proxy')
        if max(s['q']for s in others)>=pk['Q']+.5:trigger.append('external_alias')
        family_ok=pk['Q']>=5. and pk['pmax']<.01
        weak=pk['Q']>=4. and pk['pmax']<.25 and pk['projected']>=4.5
        rows['selection'].append(dict(**h,Q=pk['Q'],mass=pk['msini'],prior=pk['prior'],pmax=pk['pmax'],projection=pk['projected'],control=int(ctrl),flags='|'.join(trigger),
                                     qualified=int(family_ok and not trigger),secondary=int(weak and not trigger and not family_ok)))
    # At most one possible preregistration, never a release instruction.
    selected=next((r['index']for k in ['qualified','secondary']for r in rows['selection']if r[k]),-1)
    for r in rows['selection']:r['priority']=int(r['index']==selected)
    return rows
def save(z):
    RESULT.mkdir(exist_ok=True)
    for k,v in z.items():
        if v:exact(RESULT/(k+('.csv.gz'if k in ('random','leave_one')else'.csv')),v)
def run(first,second):
    x=load_disc(first,second);old=pull_old()
    res=compute(x,old);save(res)
    print('sign',[(r['planet'],round(r['canonical_z'],3),round(r['opposite_z'],3))for r in res['controls']if r['track']=='wapiti'])
    for r in res['selection']:print(r['track'],np.round([r[k]for k in ['primary_P','Q','mass','pmax','projection']],5),r['flags'],r['priority'])
    print(res['comparison'])
if __name__=='__main__':
    if sys.argv[1]=='synthetic':
        x=synthetic();z=compute(x,rep=79);print({k:len(v)for k,v in z.items()});print(z['selection'][0])
        assert abs(z['selection'][0]['primary_P']-24.675)<.06
    elif sys.argv[1]=='discovery':run(*sys.argv[2:])
    else:raise ValueError('scope')
