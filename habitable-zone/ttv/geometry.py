"""Conservative TESS-geometry cross-check. This file requests no fluxes."""
from census import *
def run():
 old=Path(os.environ['OLD']);sys.path.append(str(old/'.deps'))
 import tess_stars2px as tp
 d=pd.read_csv('sample.csv').drop_duplicates('KIC').copy(); q=xyz(d.ra,d.dec)
 d['pilot_separation']=np.inf; g={}
 for name in ['nearby','new_near','other_near','more_hosts','short_hosts']:
  p=old/'results'/(name+'.csv');w=pd.read_csv(p,usecols=['ra','dec']).dropna()
  a=2*np.arcsin(cKDTree(xyz(w.ra,w.dec)).query(q)[0]/2)*206264.806
  d['pilot_separation']=np.minimum(d.pilot_separation,a)
  g[name]=dict(rows=len(w),sha256=digest(p))
 d['no_roster_overlap']=(~d.tess_guard)&(d.pilot_separation>315)
 sc=tp.TESS_Spacecraft_Pointing_Data()
 visits=[]
 for i,n in enumerate(sc.sectors):
  if not 1<=n<=110:continue
  fp=sc.fpgObjs[i]
  for j in range(4):
   x,y,z=fp.rmat4[j]@q.T
   ii=np.where(z>np.cos(np.radians(18.5)))[0]
   for k in ii:
    lon=np.rad2deg(np.arctan2(y[k],x[k]))%360
    lat=np.rad2deg(np.arcsin(z[k]))
    if not fp.star_in_fov(lon,lat):continue
    ccd,xy,_=fp.mm_to_pix(j,fp.optics_fp(j,lon,lat));cx=xy[0]+45;cy=xy[1]+1
    margin=min(cx-44,2093-cx,cy,2049-cy)
    if margin<=5:continue
    s=d.iloc[k]
    visits.append(dict(KIC=s.KIC,num=s.num,role=s.role,sector=int(n),camera=j+1,ccd=int(ccd+1),col=cx,row=cy,edge=margin,bjd_midpoint=sc.midtimes[i],no_roster_overlap=s.no_roster_overlap))
 v=pd.DataFrame(visits).sort_values('edge',ascending=False).drop_duplicates(['KIC','sector']).sort_values(['KIC','sector'])
 v.to_csv('geometry.csv',index=False,float_format='%.11g')
 h=v.groupby('KIC').sector.apply(lambda x:' '.join(x.astype('str')))
 d['projection']=d.KIC.map(h)
 d['nvisits']=d.KIC.map(v.groupby('KIC').size()).fillna(0)
 d['n97plus']=d.KIC.map(v[v.sector>=97].groupby('KIC').size()).fillna(0)
 d['n98plus']=d.KIC.map(v[v.sector>=98].groupby('KIC').size()).fillna(0)
 g['stellar_projection_tool']=dict(version=str(getattr(tp,'__version__','unspecified')),sha256=digest(tp.__file__))
 save(P/'geometry.json',g)
 d[['KIC','num','role','kepler_name','ra','dec','pilot_separation','tess_guard','no_roster_overlap','projection','nvisits','n97plus','n98plus']].to_csv('geometry_summary.csv',index=False,float_format='%.10g')
 print(d.groupby(['role','no_roster_overlap']).agg(n=('KIC','size'),visits=('nvisits','sum'),late=('n97plus','sum'),nlate=('n97plus',lambda x:np.sum(x>0))))
 print('science sectors', v[v.role.eq('science')].sector.value_counts().sort_index().to_dict())
if __name__=='__main__':run()
