"""Scope-only detector screening with public MORC corners. No observational headers or masks."""
from alignment import *
import numpy as np
def project(tab,a,idx):
 r=np.radians(float(a['dec']));z=np.array([float(a['ra']),float(a['dec'])])
 p=(tab[:,4+2*idx:6+2*idx]-z)*np.array([math.cos(r),1.])*3600.
 m=np.argmin(np.linalg.norm(p[2::5],axis=1));sub=tab[m*5:m*5+5]
 assert np.all(sub[:,:2]==sub[0,:2])
 x=np.column_stack([p[m*5:m*5+5],np.ones(5)])
 A=np.linalg.lstsq(x,sub[:,[3,2]],rcond=None)[0]
 sv=np.linalg.svd(A[:2],compute_uv=False);assert np.min(sv)>.21 and np.max(sv)<.29
 residual=np.max(np.linalg.norm(x@A-sub[:,[3,2]],axis=1))
 xc,yc=A[2];margin=min(xc-17.,1106.-xc,yc-25.,1038.-yc)
 return A[:2],dict(module=int(sub[0,0]),output=int(sub[0,1]),col=xc,row=yc,margin=margin,plate_error=residual)
def wings(d,delta):
 # Coughlin et al. AJ 147 119 equations 9 and 10. G is a proxy for the Kepler band.
 ratio=.5*(math.exp(-(d/6.73)**2)+.406**2/(d*d+.406**2))*10**(.4*delta)
 return 1.e6*ratio/(1.+ratio),1.e6*10.*ratio/(1.+10.*ratio)
def run():
 src=D/'static/corners.txt';assert digest(src.read_bytes())==json.loads(Path(str(src)+'.meta.json').read_text())['sha256']
 t=np.loadtxt(src,skiprows=4);assert t.shape[0]==420
 per=[];geom=[];warn=[];s=json.load((D/'cones3.json').open())
 for k,stars in s.items():
  a=stars[0]; allrisk=[]
  for i,year in enumerate([2009.6,2010.4,2011.5,2013.4]):
   A,h=project(t,a,i);geom.append(dict(KIC=k,orientation=i,**h))
   for b in stars[1:]:
    x,y=position(a,year);u,v=position(b,year)
    delta=np.array([(u-x)*math.cos(math.radians((y+v)*.5)),v-y])*3600.
    dc,dr=delta@A
    sep=np.linalg.norm(delta);g=float(b['phot_g_mean_mag']);dg=g-float(a['phot_g_mean_mag'])
    if dg>9. or (sep>=43. and g>=12.):continue
    nominal,stress=wings(sep,-dg)
    # All orientations are screened, irrespective of which holdout would use the angle.
    rowcol=False
    if g<12.:
     allrisk.append((abs(dc),abs(dr),g))
     rowcol=abs(dc)<=3.75 and abs(dr)<=max(10.,10.**(.4*(12.-g))+4.)
    per.append(dict(KIC=k,orientation=i,source=b['source_id'],sep=sep,dG=dg,G=g,dcol=dc,drow=dr,bleed_risk=int(rowcol),nominal_ppm=nominal,stress_ppm=stress))
  group=[v for v in per if v['KIC']==k]
  risk=sorted({v['source'] for v in group if v['bleed_risk']})
  warn.append(dict(KIC=k,margin=min(v['margin']for v in geom if v['KIC']==k),aligned=' '.join(risk),bright=len(allrisk)//4,source_count=len({v['source']for v in group})))
 write(D/'proj.csv',per);write(D/'placement.csv',geom);write(D/'warning.csv',warn)
 print('Bad margin',[(v['KIC'],v['margin'])for v in warn if v['margin']<12])
 print('Saturation/column caution',[(v['KIC'],v['aligned'])for v in warn if v['aligned']])
 for v in per:
  if v['KIC']=='8845205'and v['G']<11 and v['sep']<50: print(v)
if __name__=='__main__':run()
