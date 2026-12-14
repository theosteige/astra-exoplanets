"""Compare selected C12 downward ramps with all matching cadence gaps in the trained arms."""
import numpy as np
import pandas as pd
from blockchallenge import ROOT,OUT,SEAL,verify,authorize,allocation,retrieve_masked,partition,read,emit,CAD,mad,shape
from scipy.optimize import minimize_scalar


def slope(a):
    return (a@np.arange(-2,3))/10.


def score(t,y,slot,sigma,j,selected):
    # Require one missing observation separating two consecutive runs.
    if j<9 or j+5>=len(t):return
    if slot[j+1]-slot[j]!=2 or slot[j]-slot[j-9]!=9 or slot[j+5]-slot[j+1]!=4:return
    ix=np.arange(j-9,j+6)
    x=(t[ix]-t[j])/CAD
    z=y[ix]
    outside=(x<-5.5)|(x>1.5)
    coeff=np.polyfit(x[outside],z[outside],1)
    resid=(np.polyval(coeff,x)-z)/sigma
    f=resid[5:10]
    return dict(terminal_bkjd=t[j],slot=slot[j],residue=int(slot[j]%12),selected=selected,
                mean_before=f.mean(),slope=slope(f),step=f[-1]-resid[10],end=f[-1],
                prior=resid[:4].mean(),after=resid[10:14].mean(),sigma=sigma,
                **{f's{k}':v for k,v in enumerate(resid)})


def compare(episodes,table):
    # Estimate one empirical instrument template outside selected windows.
    # Choose other strong one-sided downward ramps with at least two sigma
    # mean contrast. Their selection makes the comparison descriptive.
    train=table[~table.selected&(table.mean_before>=2.)].copy()
    ref=[f's{i}'for i in range(15)]
    if len(train)<3:return []
    samples=train[ref].to_numpy()
    norm=np.linalg.norm(samples,axis=1)
    template=np.median(samples/norm[:,None],axis=0)
    out=[]
    for q in episodes:
        f=q[ref].to_numpy(dtype=float)
        res=lambda form:np.sum((f-max(0.,f@form/(form@form))*form)**2)
        t=(np.r_[np.arange(-9,1),np.arange(2,7)])*CAD
        best=(np.inf,np.nan,np.nan)
        for width in np.linspace(.046,.20,31):
            trial=minimize_scalar(lambda c:res(shape(t-c,width)),bounds=(-4*CAD,0.),method='bounded')
            best=min(best,(trial.fun,width,trial.x))
        form=template
        out.append(dict(event=q.terminal_bkjd,n_templates=len(train),amp=f@form/(form@form),
                        correlation=(f@form)/np.linalg.norm(f)/np.linalg.norm(form),
                        rms_ramp=np.sqrt(res(form)/len(f)),rms_transit=np.sqrt(best[0]/len(f)),
                        width=best[1],offset_from_gap=best[2],sigma=q.sigma))
    return out


def main():
    authorize(SEAL);verify()
    r=allocation()[246417776]
    assert r.train==12
    inv,arms=partition(retrieve_masked(r.epic),r)
    data=read(ROOT/'edge_events.csv.gz')
    sel=data[(data.epic==str(r.epic))&(data.sign==1)&data.inspect].drop_duplicates(['arm','last_core'])
    assert len(sel)==3 and sel.terminal.all()
    windows=[];info=[];extra=[]
    for side,(t,y)in zip('LR',arms,strict=True):
        slot=np.rint((t-inv['first'])/CAD).astype(int)
        err=np.max(np.abs((t-inv['first'])/CAD-slot))
        assert err<.5 and np.min(np.diff(slot))>=1
        allgaps=np.flatnonzero(np.diff(slot)==2)
        noise=mad(np.diff(y)[np.diff(slot)==1])*2.**-.5
        endpoints=sel.loc[sel.arm==side,'last_core'].to_numpy()
        rows=[]
        for j in allgaps:
            chosen=bool(np.min(abs(t[j]-endpoints))<1.e-7)
            rec=score(t,y,slot,noise,j,chosen)
            if rec is not None:rows.append(dict(arm=side,**rec))
        q=pd.DataFrame(rows)
        assert q.selected.sum()==len(endpoints)
        q['rank']=q.mean_before.rank(ascending=False,method='min').astype(int)
        windows.append(q)
        residues=np.bincount(slot[allgaps]%12,minlength=12)
        info.append(dict(arm=side,n=len(t),drift_max=err,gaps1=len(allgaps),complete=len(q),strong=sum(q.mean_before>2.),
                       strong_opp=sum(q.mean_before< -2.),slope_pos=sum((q.mean_before>2.)&(q.slope>0.)),
                       median=q.mean_before.median(),slope=q.slope.median(),n_selected=len(endpoints),
                       **{f'mod_{i}':v for i,v in enumerate(residues)}))
        print(side,len(allgaps),residues.tolist(),len(q),flush=True)
        print(q.nlargest(9,'mean_before')[['terminal_bkjd','slot','residue','selected','mean_before','slope','step','rank']].round(4).to_string(index=False))
    allwin=pd.concat(windows,ignore_index=True)
    selected=[v for _,v in allwin[allwin.selected].iterrows()]
    extra=compare(selected,allwin)
    print(pd.DataFrame(info).round(4).to_string(index=False))
    print(pd.DataFrame(extra).round(4).to_string(index=False))
    emit(ROOT/'C12_windows.csv.gz',allwin)
    emit(ROOT/'C12_gaps.csv',pd.DataFrame(info))
    emit(ROOT/'C12_comparison.csv',pd.DataFrame(extra))


if __name__=='__main__':main()
