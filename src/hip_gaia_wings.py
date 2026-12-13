"""Check whether faint on-board detections track Gaia's scan axes or the sky."""
from hip_gaiatime import *
from scipy.spatial import cKDTree
def solve():
    a=pd.read_csv(REG/'gaia_onboard.csv')
    tid=a.transit_id.values.astype('int64')
    a['fov']=1+((tid>>15)&3)
    a['row']=(tid>>12)&7
    a['pix']=tid&4095
    a['t_af']=((tid>>17)&0x000003FFFFFFFFFF)*.0002048
    star=a.mag_est<13.
    x=pd.read_csv(G/'hip_unrestricted.csv.gz')
    host=x[x.source_id==GID].iloc[0]
    t=Time(2457000.+a.time_approx.values,format='jd',scale='tdb')
    a['e']=(a.ra_low_precision-host.ra)*3600.*np.cos(np.deg2rad(host.dec))-(t.jyear-host.ref_epoch)*host.pmra*.001
    a['n']=(a.dec_low_precision-host.dec)*3600.-(t.jyear-host.ref_epoch)*host.pmdec*.001
    a['r']=np.hypot(a.e,a.n)
    r=a[star].reset_index(drop=True)
    j=np.argmin(abs(a.t_af.values[:,None]-r.t_af.values[None,:]),axis=1)
    a['dt']=a.t_af.values-r.t_af.values[j]
    a['db']=a.pix.values-r.pix.values[j]
    a['dx']=a.e.values-r.e.values[j];a['dy']=a.n.values-r.n.values[j]
    a['dra']=np.rad2deg(np.arctan2(a.dx,a.dy))%360.
    a['type']=np.where(star,'bright','faint')
    a['pa']=np.nan
    for fo in (1,2):
        F=scan(fo)
        m=a.fov==fo
        pick=np.argmin(abs(a.t_af.values[m,None]-F.obmt_time.values[None,:]*1e-9),axis=1)
        a.loc[m,'pa']=F[f'scan_angle_fov{fo}'].values[pick]
    a['angle']=(a.dra-a.pa)%360.
    a['along']=np.sin(np.deg2rad(a.pa))*a.dx+np.cos(np.deg2rad(a.pa))*a.dy
    a['across']=np.cos(np.deg2rad(a.pa))*a.dx-np.sin(np.deg2rad(a.pa))*a.dy
    a['group']=np.rint(a.t_af/30.).astype(int)
    a.to_csv(REG/'gaia_wings.csv',index=False)
    wings=a[~star]
    ang=np.rad2deg(np.arctan2(abs(wings.along),abs(wings.across)))
    print('onboard bright unique groups',a.loc[star,'group'].nunique(),'faint pairs',len(wings),'median sep',np.median(wings.r),'within 8 degrees axis',sum(np.minimum(ang,90.-ang)<8.))
    print(wings[['time_approx','mag_est','e','n','dt','db','along','across','pa','angle']].sort_values('mag_est').head(12).round(4).to_string(index=False))
    print('fourfold sky, scan',np.abs(np.mean(np.exp(4j*np.deg2rad(wings.dra)))),np.abs(np.mean(np.exp(4j*np.deg2rad(wings.angle)))))
    for j in ['dra','angle']:
        A=wings[wings.r<2.5]
        v=np.deg2rad(A[j])
        pos=np.c_[A.r*np.cos(v),A.r*np.sin(v)]
        tree=cKDTree(pos)
        print(j,'crowding',np.percentile(tree.query_ball_point(pos,.2,return_length=True),[50,95,100]))
if __name__=='__main__':solve()

