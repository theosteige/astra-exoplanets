"""Metadata gate. Science list by reported candidate exclusions and physical sensitivity forecast."""
from aliases import *
import re
KNOWN=['TOI-700','TOI-4559','TOI-712','TOI-4662','NGTS-4','TOI-470','NGTS-1']
def initial():
 p=pd.read_csv(D/'potential.csv');p['priority']=p.index+1
 p=p[(p.rad<.25)|(p.priority<=100)].copy()
 t=pd.read_csv(H/'controls.csv',dtype={'GAIA_DR2_ID':str});u=t[t.hostname.isin(KNOWN)].copy()
 assert len(p)==182 and set(u.hostname)==set(KNOWN)
 return p,u
def metadata():
 p,u=initial()
 keys=sorted(set(p.key)|set(u.SOURCE_ID))
 assert len(keys)==189 and all(re.fullmatch('NGTSJ[0-9]{6}\\.[0-9][+-][0-9]{6}',x)for x in keys)
 rows=[]
 for n in range(0,len(keys),50):
  subset=keys[n:n+50]
  q='SELECT SOURCE_ID,RA_NGTS,DEC_NGTS,NPTS,NPTS_TOTAL,GAIA_DR2_ID,TWOMASS_ID FROM safcat.NGTS_SOURCE_CAT_V2 WHERE SOURCE_ID IN ('+','.join("'"+x+"'"for x in subset)+')'
  b=tap('ESO',f'npts{n:03}',q)
  f=pd.read_csv(io.BytesIO(b),dtype={'GAIA_DR2_ID':str})
  assert sorted(f.SOURCE_ID)==subset
  rows.append(f)
  print(n,len(f),flush=True)
 a=pd.concat(rows).sort_values('SOURCE_ID');a.GAIA_DR2_ID=a.GAIA_DR2_ID.str.strip()
 schema=[s.split()for s in (M/'release154.txt').read_text().splitlines()if re.match(r'^\s*NG[0-9]',s)]
 t=pd.DataFrame(schema,columns=['field','camera','sources','NPTS_TOTAL','start_day','end_day'])
 assert len(t)==72;t.NPTS_TOTAL=t.NPTS_TOTAL.astype(int);t.field=t.field.str.replace('−','-',regex=False)
 assert t.NPTS_TOTAL.nunique()==72
 # Table 2 counts initial raw exposures, which exceed the released cadence counts.
 # Match unique released NPTS_TOTAL groups to Table 2 using their field centers.
 q=pd.read_csv(M/'npts.gz');x=(q.a+q.b).to_numpy()/2;y=(q.c+q.d).to_numpy()/2
 x[(q.b-q.a)>180]=1.0
 ra=np.array([(int(v[2:4])+int(v[4:6])/60.)*15. for v in t.field])
 dec=np.array([(1. if v[6]=='+'else -1.)*(int(v[7:9])+int(v[9:11])/60.)for v in t.field])
 dist=np.hypot(y[:,None]-dec,((x[:,None]-ra+180.)%360.-180.)*np.cos(np.radians(dec)))
 match=np.argmin(dist,axis=1);assert len(set(match))==72 and dist.min(axis=1).max()<.45
 t=t.iloc[match].reset_index(drop=True).rename(columns={'NPTS_TOTAL':'raw_images'})
 t['NPTS_TOTAL']=q.NPTS_TOTAL
 z=a.merge(t,on='NPTS_TOTAL',validate='m:1');assert len(z)==189
 z.to_csv(D/'exposures.csv',index=False)
 print('N',len(z),z.field.nunique(),sum(z.NPTS_TOTAL),sum(z.NPTS),z.NPTS_TOTAL.min(),z.NPTS_TOTAL.max(),flush=True)
if __name__=='__main__':metadata()
