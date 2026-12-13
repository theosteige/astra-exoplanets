"""Trace the precise LEO secondary warnings to the original time windows.
Compare each with the unflattened FFI and two-minute series under Matérn noise.
Descriptive consistency check after a phase scan, never a planet probability.
"""
from hip_ffi_sky import *
import hip_ffi_leo as vl
from hip_phot import native
from hip_auxlikelihood import projector,grid,qnorm
from scipy.special import softmax
from functools import lru_cache
p,e,k,b,h=BODIES['outer']
d=h/24.
def setup(sec):
    z=load(sec)
    return times(sec,z)
by_sec={s:setup(s)for s in secs}
vl.load=lambda s:by_sec[s];vl.times=lambda sec,a:a
def fromleo(row):
    phase=row.phs_sec
    known=row.dep_sec*1.e6
    out=[]
    for s in secs:
        t,r,y,err,sec=vl.sector(s,row.bkg,row.aperture,row.veto,row.mode).T
        cy=np.rint((t-e)/p-phase).astype(int)
        x=t-(e+(cy+phase)*p)
        m=abs(x)<.5*d
        if not m.any():continue
        z=ffi(s,row.bkg)
        for j in np.unique(cy[m]):
            m1=m&(cy==j);wt=1.e-12/(err[m1]**2)
            c=e+(j+phase)*p
            a=z[abs(z.t-c)<.5*d]
            st=native(s);inside=abs(st['TIME']-c)<.5*d
            pred=np.sum(inside&(st['QUALITY']==0))
            out.append(dict(run=row.run,sec=s,cy=j,phase=phase,center=c,n=m1.sum(),weight=wt.sum(),
                ppm=1.e6*(row.zpt-np.average(y[m1],weights=wt)),leo=known,
                sig=row.sig_sec,flag=('significant secondary' in row.fp_notes),
                clean2min=pred,n2min=inside.sum(),sky_min=a.sky.min(),sky_max=a.sky.max(),
                sky=a.sky.median(),mot=a.motion_distance.max(),time_from_edge=(c-z.t.min())*24.))
    for q in out:
        q['share']=q['weight']/sum(w['weight']for w in out)
        q['contribution']=q['ppm']*q['share']
        q['remainder']=sum(v['ppm']*v['weight']for v in out if v!=q)/max(1.e-16,sum(v['weight']for v in out if v!=q)) if len(out)>1 else np.nan
    assert abs(known-sum(v['contribution']for v in out))<.0001,(row.run,known,out)
    return out
@lru_cache(None)
def ffi(s,mode):return pd.read_parquet(D/f'ffi_{s}_{mode}.parquet')
def datasets(s):
    t=native(s)
    for field,mask in [('PDCSAP_FLUX','first'),('SAP_FLUX','first'),('SAP_FLUX','all')]:
        tm=t['TIME'];y=t[field];f=t[field+'_ERR']
        ok=np.isfinite(tm+y+f)&(y>0)&(f>0)
        if mask=='first':ok&=t['QUALITY']==0
        yield field+'_'+mask,tm[ok],y[ok],f[ok],120.
    for mode,key,kind in [('column','pld25','both'),('column','pld25','none'),('simple','raw20','none'),('ring','pld25','sky500')]:
        a=ffi(s,mode)
        z=a[cut(a,kind)]
        yield mode+'_'+key+'_'+kind,z.t.to_numpy(),z[key].to_numpy(),None,a.exp.iloc[0]
def details(phase,reference=500.,window=.72):
    rows=[]
    for s in secs:
        for mode,t,y,err,exp in datasets(s):
            cy=np.rint((t-e)/p-phase).astype(int)
            x=t-(e+(cy+phase)*p)
            ok=mask_training(t)
            idx=(abs(x)<window)&ok
            for j in np.unique(cy[ok&(abs(x)<.5*d)]):
                i=idx&(cy==j)
                dt=x[i];tc=t[i];f=y[i]
                ninside=sum(abs(dt)<.5*d)
                if len(dt)<10 or ninside<2:continue
                a=dict(sec=s,cy=j,phase=phase,center=e+(j+phase)*p,mode=mode,n=len(dt),nin=ninside,
                    before=sum(dt<-.5*d),after=sum(dt>.5*d),ref=reference,span=window)
                q=np.median(f)
                norm=(f/q-1.)*1.e6
                sig=robust(np.diff(norm))/np.sqrt(2.)
                sig=np.full(len(tc),sig) if err is None else err[i]/q*1.e6
                if a['before']+a['after']<5:
                    rows.append(a)
                    continue
                X=np.c_[np.ones(len(dt)),dt]
                for gap in np.flatnonzero(np.diff(dt)>.11):
                    X=np.c_[X,np.arange(len(dt))>gap]
                # Mean depth for a box at the exact phase and nominal duration.
                g=np.clip((.5*d-abs(dt))*86400./exp+.5,0.,1.)
                if np.linalg.matrix_rank(np.c_[g,X])<=X.shape[1]:rows.append(a);continue
                a.update(fixed(tc,norm,X,sig,g,ref=reference))
                rows.append(a)
    return rows
def collect():
    a=pd.read_csv(D/'leo_summary.csv')
    a=a[(a.body=='outer')&~a.bkg.str.contains('L')]
    v=pd.DataFrame([item for row in a.itertuples() for item in fromleo(row)])
    v.to_csv(D/'secondary_decompose.csv',index=False)
    hard=v.loc[v.groupby('run').contribution.idxmax()].sort_values('phase')
    hard.to_csv(D/'secondary_max.csv',index=False)
    label='column_pld25_both_mask_outer'
    q=v[v.run==label]
    print(q[['sec','cy','center','n','ppm','share','contribution','remainder','leo','clean2min','sky']].round(3).to_string(index=False))
    print(hard[hard.flag].groupby(['sec','cy']).size())
    selected=hard[hard.flag].copy()
    selected['rounded']=selected.phase.round(3)
    z=selected.sort_values('sig',ascending=False).drop_duplicates('rounded')
    phases=np.unique(np.r_[q.phase.iloc[0],z.phase.to_numpy(),.5])
    t=pd.DataFrame([r for ph in phases for r in details(ph)])
    t.to_csv(D/'secondary_details.csv',index=False)
    f=t[t.phase==q.phase.iloc[0]]
    print(f[f['mode'].isin(['PDCSAP_FLUX_first','column_pld25_both','simple_raw20_none','SAP_FLUX_all'])][['sec','cy','mode','nin','before','after','depth','lo','hi','delta']].round(2).to_string(index=False))
if __name__=='__main__':collect()
