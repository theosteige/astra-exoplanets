"""Infer the putative direction of the metadata row shift. No new flux, errors or times."""
from layout import *
from flags import bits
import warnings
warnings.simplefilter('ignore', category=Warning)
MIR=D/'mirror'
def generate():
 a=table(D/'roster.csv');s={x['SOURCE_ID']:int(x['sources'])for x in npts}
 layout={};seen=[];links=[]
 for v in load(ROOT/'crosswalk.json'):
  if v['bit_pass']:continue
  sky=v['field']
  if sky not in layout:layout[sky]=field(sky)
  m=layout[sky];i=int(m.loc[v['key']].idx);l=len(m);extras=s[v['key']]-l
  pos=[]
  for item in v['matches']:
   other=item['key'];g=m.loc[other];j=int(g.idx);gap=(i-j)%l
   near=1<=gap<=extras
   seen.append(dict(index=v['index'],label=v['key'],field=sky,key=other,ra=float(g.RA_NGTS),dec=float(g.DEC_NGTS),raw_sources=s[v['key']],released_sources=l,offset=gap,possible=near,median_ratio=item['median_ratio']))
   if near:pos.append((gap,other,item))
  if len(pos)!=1:
   print('UNCERTAIN',v['index'],sky,i,l,extras,[z['offset']for z in seen if z['label']==v['key']],flush=True);continue
  gap,other,item=pos[0]
  if abs(item['median_ratio']-1)>.03:print('MEDIAN',v['index'],item['median_ratio'])
  row=dict(index=v['index'],key=v['key'],field=sky,physical=other,idx=i,nfield=l,omitted=extras,observed_offset=gap,probe=m.index[(i+gap)%l],label_ra=float(m.iloc[(i+gap)%l].RA_NGTS),label_dec=float(m.iloc[(i+gap)%l].DEC_NGTS),required_counts=v['official_counts'])
  links.append(row)
 return seen,links
def write(p,b):
 if p.exists():assert p.read_bytes()==b
 else:save(p,b)
def audit(seen,links):
 p=D.parent.parent/'k2/design/tail19/sample.csv'
 assert digest(p)=='e043daa64210499346ca9e82201a1c514da52663639be8a550e755baa2064e0e'
 tab=pd.read_csv(p);assert len(tab)==152
 samples=dict(alternates=pd.DataFrame(seen),probes=pd.DataFrame(links).rename(columns={'label_ra':'ra','label_dec':'dec'}),original=pd.read_csv(D/'roster.csv'))
 def unit(ra,dec):
  a,b=np.radians(ra),np.radians(dec);return np.array([np.sin(a)*np.cos(b),np.cos(a)*np.cos(b),np.sin(b)]).T
 out=dict(guard_sha=digest(p),rows=len(tab),sets={})
 for k,d in samples.items():
  z=unit(d.ra,d.dec);best=1.e9;bad=[]
  for c,e in [('ra','dec'),('ra16','dec16'),('xra','xdec')]:
   if c not in tab:continue
   for dt in [-16.,0.,10.]:
    ra=tab[c]+dt*tab.pmra.fillna(0.)/3.6e6/np.cos(np.radians(tab[e]));dec=tab[e]+dt*tab.pmdec.fillna(0.)/3.6e6
    sep=np.rad2deg(np.arccos(np.clip(z@unit(ra,dec).T,-1,1)))*3600.
    best=min(best,np.nanmin(sep))
    for i,j in zip(*np.where(sep<315.)):bad.append((int(d.iloc[i]['index']),int(tab.epic.iloc[j])))
  out['sets'][k]=dict(n=len(d),closest_arcsec=round(float(best),3),conflicts=sorted(set(bad)))
 return out
def plan():
 assert verify()==H
 MIR.mkdir(exist_ok=True)
 unresolved,links=generate();print('possible',len(unresolved),'links',len(links),flush=True)
 write(MIR/'physical_guard.csv',pd.DataFrame(unresolved).to_csv(index=False,float_format='%.11f').encode())
 for name,record0 in [('probes',links),('tail19',audit(unresolved,links))]:
  write(MIR/(name+'.json'),(json.dumps(record0,indent=1,allow_nan=False)+'\n').encode())
 print(load(MIR/'tail19.json'))
if __name__=='__main__':plan()
