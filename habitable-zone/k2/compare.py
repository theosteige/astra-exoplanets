"""Registration-level agreement across linear and pixel-level detrending reductions.
These use the discovery photons and cannot constitute independent recovery.
"""
from check_products import *
from joint import *
def compare(epic,v,modes=('mast','ever')):
 r=sample()[epic];e,p,d,sg=[v[k]for k in ['first','period','duration','sign']]
 rows=[];provenance=[]
 for campaign in r.train:
  b,m=retrieve(epic,campaign)
  st,y=series(b)
  masks=np.zeros(len(st),dtype=int)
  channels=[('K2SFF',st,y,masks)]
  provenance.append(m)
  for label in modes:
   rec=records(epic,campaign,label)
   if not rec:continue
   a,h,s=rec
   provenance.append(json.loads((A/f'checks/{epic}/{label}_{campaign}.fits.json').read_text()))
   if h.get('BJDREFI')!=2454833 or h.get('TIMESYS')!='TDB':raise ValueError('bad dates')
   for code in (['FLUX','FCOR']if label=='ever'else['PDCSAP_FLUX','SAP_FLUX']):
    x=s['TIME'].astype(float);f=s[code].astype(float);q=s['QUALITY' if label=='ever'else 'SAP_QUALITY'].astype(int)
    good=np.isfinite(x)&np.isfinite(f)&(f>0)
    f=(f[good]/np.median(f[good])-1)*1e6
    channels.append((label+'_'+code,x[good],f,q[good]))
  for name,t,flux,qu in channels:
   for label,mask in ([('as_given',0)]if name=='K2SFF'else[('hard',1130799),('zero',-1),('no_thruster',1572864)]):
    g=(qu&mask)==0
    x,z=t[g],flux[g]
    if len(x)<150:continue
    sig=max(8.,mad(np.diff(z)[np.diff(x)<CAD*1.5])*.70710678)
    for j in range(math.ceil((x.min()-e-.5*d)/p),math.floor((x.max()-e+.5*d)/p)+1):
     mid=e+j*p
     q=abs(t-mid)<.5*d
     row=dict(epic=epic,series=name,quality=label,campaign=campaign,cycle=j,center=mid,good_count=int(sum(g&q)),all_count=int(q.sum()),quality_bits=' '.join(str(int(i))for i in qu[q]),supported=False,depth_ppm=None,err_ppm=None,z=None,n=None,chi=None)
     l=win(x,z,sig,mid,d)
     if l:
      l.camp=campaign;l.j=j
      o=diagnostics(l,e,p,d,.13,sg)
      if o:row.update(supported=True,depth_ppm=o['depth'],err_ppm=o['err'],z=o['z'],n=o['n'],chi=o['chi'])
     rows.append(row)
 return rows,provenance
def show(t,x,modes):
 rows,files=compare(t,x,modes)
 k=Path('tmp/comparison');k.mkdir(exist_ok=True)
 with (k/f'{t}.csv').open('w')as f:
  w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
 (k/f'{t}.json').write_text(json.dumps(files,indent=2)+'\n')
 for z in rows:
  if z['quality'] not in ['hard','as_given','zero']:continue
  print(z['series'],z['quality'],z['campaign'],z['cycle'],z['good_count'],*[round(float(z[u]),2)if z[u]is not None else '-'for u in ['depth_ppm','err_ppm','z','chi']],flush=True)
if __name__=='__main__':
 x=json.loads(Path(sys.argv[1]).read_text())['trial'];show(int(x['epic']),x,sys.argv[2:])
