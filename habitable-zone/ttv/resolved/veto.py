"""Ancillary fixed-template tests on extra events only. No fitted verification phases."""
from verify_score import selected,quarter,phasebank,summarize,residual,LC
from pathlib import Path
from discovery import loaded,BASE
import numpy as np,json,os
from family import family_obj
def short_checks(long,half,curves):
 assert long['KIC']==half['KIC']==9718066 and long['choice']==1 and half['choice']==2
 p,e,d=long['prediction']['nominal'];p2,e2,d2=half['prediction']['nominal']
 # Remove all samples in and near either declared primary clock and its fitting baseline.
 # All evaluated extra events are on different data from either direct test.
 data=[]
 for z,t,s,f in selected(long,curves):
  u=(abs(residual(t,p,e))>5.6*d+LC)&(abs(residual(t,p2,e2))>5.6*d2+LC)
  v=quarter(z,t[u],s[u],f[u])
  if v is not None:data.append(v)
 results={}
 for factor in [4,11,22,44]:
  trial=dict(nominal=[p/factor,e,d])
  raw=phasebank(trial,data,False,trials=2048)
  a=summarize(raw,0,2,2);b=summarize(raw,1,2,2)
  assert all(abs(residual(x['time'],p,e))>5.6*d+LC and abs(residual(x['time'],p2,e2))>5.6*d2+LC for x in raw['events'])
  flag=bool(a.get('z',0.)>=4. and b.get('z',0.)>=3. and a.get('p_phase',1.)<.005)
  results[str(factor)]=dict(period=p/factor,primary=a,sap=b,flag=flag)
 return results
if __name__=='__main__':
 root=Path(os.environ.get('SHORT_ROOT',str(BASE)))
 out=short_checks(family_obj(9718066,1),family_obj(9718066,2),list(loaded(9718066,root/'derived')))
 (root/'veto.json').write_text(json.dumps(out,indent=1,allow_nan=False)+'\n')
 for f,v in out.items():print(f,round(v['period'],6),v['primary']['n'],round(v['primary'].get('z',0.),3),round(v['sap'].get('z',0.),3),v['flag'])
