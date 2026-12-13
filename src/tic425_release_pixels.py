"""Bundle small arrays for a portable image-level re-fit.

Only pixels used in a transit window and its own comparison baseline are included.
The calibrated camera response, position terms and catalog of possible displacements
are frozen. No measured brightness change is encoded in those design columns.
"""
from tic425_pixels import *
from tic425_release import D,A,extracts
import shutil
def build():
    forecast()
    frames=make('motion',False)[0]
    assert len(frames)==9
    targets=stars().sort_values('r').head(6)
    c=pd.concat([targets,stars()[stars().ID.astype(str).str.split('.').str[0]=='425561258']])
    assert len(c)==7
    c[['id','ID','phot_g_mean_mag','mag','r','E','N']].to_csv(A/'field.csv',index=False)
    out={};seen={}
    for j,u in enumerate(frames):
        s=u.s;a,r,ok=frame(s,False)
        tc=u.tc;tm,_,X,_,ii=u.trace
        f=ps.sub(T,s,u.k)
        desc=json.loads(f.with_suffix('.json').read_text())
        # TIME indexes in the reduced file differ from the FITS table.
        # Select exact BTJD on replay.
        seen[s]={k:desc[k]for k in ['sector','kind','url','name','archive_sha256','camera','ccd','size']}
        area=[at(u,*sep(u,x),cal='emp')for x in c.itertuples()]
        ek=np.eye(2)*.14
        diff=[(at(u,*x,cal='emp')-at(u,*-x,cal='emp'))/.28 for x in ek]
        B=np.column_stack([at(u),*diff])
        np.testing.assert_allclose(B[:,0],area[0],rtol=0,atol=1.e-8)
        ci=int(u.meta['cy'])
        fields=dict(sector=s,cycle=ci,tc=tc,t=tm,X=X,sel=np.flatnonzero(u.mask),shape=a.shape,x=u.x,y=u.y,
                 raw=a.f[ii][:,u.mask],err=a.e[ii][:,u.mask],ref=r.f,response=np.stack(area),B=B,
                 basis=u.M,sky=r.med[u.mask],position=np.array([sep(u,x)for x in c.itertuples()]))
        for k,v in fields.items():out[f'{j}_{k}']=np.asarray(v)
        print('prepared',s,ci,len(tm),len(u.x),flush=True)
    (A/'pixels.json').write_text(json.dumps(seen,indent=1)+'\n')
    np.savez_compressed(A/'pixels.npz',**out)
    checks=D/'checks'
    for nm in ['location_0_err.csv','locations_0.csv','neighbors_0.csv']:
        z=pd.read_csv(HOME/nm)
        z=z[(z['mode']=='motion')&(z['cov']=='white')&(z.cal=='emp')]
        if 'name'in z:z=z[(z.name=='candidate')&(z.minutes.isin([0.,48.,180.]))]
        if 'k'in z:z=z[z.k==0]
        if 'tag'in z:z=z[z.tag.isin(['all','spoc'])]
        z.to_csv(checks/nm,index=False)
    for nm in ['pixel_replay/comparisons.csv','pixel_replay/overlap.csv','aperture/summary_0.csv','inject/summary_motion.csv','inject/summary_quadsky.csv']:
        shutil.copyfile(HOME/nm,checks/Path(nm).name)
if __name__=='__main__':build()
