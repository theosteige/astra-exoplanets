"""Diagnose detector resets, per-event influence and variable pointing regressions.
The independent judging step has already been completed. All exclusions below are post-test sensitivity checks.
"""
from injections_211904757 import *
def motion():
 ep=np.median(drawtable(),axis=0)
 detail=[];invalid=[];dist={}
 for c,js in CYCLES.items():
  a=frame(c);v,hdr,ap,head,source=pixels(c)
  q=v['QUALITY'].astype(int);cad=v['CADENCENO'];t=v['TIME']
  resets=cad[(q&1048576)!=0]
  use=(q&1130799)==0
  for key in ['POS_CORR1','POS_CORR2','TIME']:use&=np.isfinite(v[key])
  bad=use&((abs(v['POS_CORR1'])>=3.)|(abs(v['POS_CORR2'])>=3.))
  for s in v[bad]:invalid.append(dict(camp=c,t=s['TIME'],quality=s['QUALITY'],cadence=s['CADENCENO'],px=s['POS_CORR1'],py=s['POS_CORR2']))
  for j in js:
   mid=ep[0]+j*ep[1]
   support=shape(t-mid,ep[2],ep[3])>.08
   gap=int(np.min(abs(cad[support,None]-resets[None,:])));dist[int(j)]=gap
   for radius in [3.5,5.5,8.]:
    v1=regression(a,mid,ep,radius=radius);z=window(a,v1,mid,ep);z.j=int(j);calibrate(z)
    u=lin([z]);delta=z.ind@np.array([u['east'],u['north']])
    core=shape(v1.t-mid,ep[2],ep[3])>.08
    norm=v1.pos[v1.pool]
    nearestd=np.min(np.linalg.norm(v1.pos[core,None,:]-norm[None,:,:],axis=2),axis=1)
    detail.append(dict(camp=c,cycle=j,radius=radius,nearest_reset_cadences=gap,
      n_support=int(sum(core)),max_leverage=max(v1.leverage[core]),median_leverage=np.median(v1.leverage[v1.pool]),
      max_distance_to_training=max(nearestd),dx=delta[0],dy=delta[1],**u))
 if invalid:save(BASE/'bad_housekeeping.csv',invalid)
 save(BASE/'pointing_sensitivity.csv',detail)
 print('reset distances',dist,'invalid',invalid,flush=True)
 return dist
def stats(blocks):
 ans=lin(blocks)
 q=local(blocks,0.)[0];est=np.array([lin([z])['estimate']for z in blocks])
 summary=dict(n=len(blocks),**ans,err=q['err'],dchi=q['delta_chisq'],sd_E=q['sigma_east'],sd_N=q['sigma_north'],
              err95_axis=q['r95_axis'],empirical_r95=q['empirical_r95'],depth_scatter=np.std(est,ddof=1)if len(est)>1 else 0.)
 return summary
def run():
 dist=motion();blocks=collect()
 for z in blocks:calibrate(z)
 mid=np.median(drawtable(),axis=0);w=views()
 rows=[];omits=[];clock=[]
 for cm in [0,5,16,18]:
  x=[z for z in blocks if not cm or z.cam.c==cm]
  for drop in x:
   selected=[z for z in x if z.j!=drop.j]
   u=stats(selected)
   omits.append(dict(camp=cm,omit=drop.j,**u))
  for guard in [-1,0,1,2]:
   pool=[z for z in x if dist[z.j]>guard]
   if len(pool)<2:continue
   per=stats(pool)
   ok=[a for a in w if dist[a.j]>guard and (not cm or a.camp==cm)]
   flux=weighted(depths(ok,mid))
   b,xy,vals=nonlinear(pool)
   rows.append(dict(camp=cm,guard=guard,**per,fcor_z=flux['z'],fcor_depth=flux['depth'],fcor_err=flux['err'],
    fcor_drop=flux['drop'],grid_dchi=b['target_delta'],grid_east=b['east'],grid_north=b['north'],grid_r95=b['r95_max']))
   print('camp',cm,'guard',guard,'n',len(pool),'fcor',round(flux['z'],2),'source',np.round([per[k]for k in ['z','east_fit','north_fit','dchi','err95_axis']],3),
         'grid',np.round([b[k]for k in ['east','north','target_delta']],3),flush=True)
   if cm==0 and guard in [1,2] and len(ok)>=3:
    y,ess=integrate(ok,nlog=15,draws=2048)
    print('posterior',guard,table(BASE/f'guard{guard}_posterior.csv',y),flush=True)
    clock+=summarize(y,ess,'guard'+str(guard))
 save(BASE/'campaign_jackknife.csv',omits);save(BASE/'reset_stress.csv',rows);save(BASE/'reset_clocks.csv',clock)if clock else None
if __name__=='__main__':run()
