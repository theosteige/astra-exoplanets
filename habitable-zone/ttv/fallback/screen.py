"""Preflight science-field cut from published stellar parameters and guard metadata."""
from identity import *
import collections
def zone(T,R,M,L=0.):
 if not T or not R or not M or R<=0 or M<=0 or not 2600<=T<=7200:return None
 y=T-5780.;L=L or R*R*(T/5772.)**4
 per=lambda coeff:365.256*(L/sum(a*y**i for i,a in enumerate(coeff)))**.75/math.sqrt(M)
 return [per([1.776,2.136e-4,2.533e-8,-1.332e-11,-3.097e-15]),per([.320,5.547e-5,1.526e-9,-2.874e-12,-5.011e-16]),T,R,M,L]
def group(n,key='KIC'):return {r[key]:r for r in read(D/n)}
def main():
 stars=group('identity.csv');y=group('cross.csv');t=group('tic.csv','TIC');m=group('shield.csv');lot=group('warning.csv')
 fields=read(D/'field.csv');peers=read(D/'neighbor_shield.csv')
 contaminated=set(r['host']for r in peers if r['conflict']=='1')
 assert len(stars)==len(y)==len(t)==len(m)==len(lot)==60
 eb=T/'eclipse/current.csv';assert digest(eb.read_bytes())==json.loads(Path(str(eb)+'.meta.json').read_text())['sha256']
 ebids={line.split(',')[0]for line in eb.read_text().splitlines()if line and not line.startswith('#')}
 ps=read(K/'ps.csv.gz')
 scores={};scenarios={}
 for v in read(D/'forecasts.csv.gz'):
  if v['name']=='jitter' and float(v['rad'])<=1.6:scores[v['KIC']]=scores.get(v['KIC'],0.)+float(v['below10'])
  if v['name']=='large_shift' and float(v['rad'])<=1.6:scenarios[v['KIC']]=scenarios.get(v['KIC'],0.)+float(v['below10'])
 cuts=[];evaluations=[]
 for k,r in stars.items():
  v=y[k];a=t[r['TIC']];q=m[k];b=lot[k];problem=[]
  if k in contaminated or q['conflict']=='1':problem.append('prior-neighbor')
  if k=='8297629':problem.append('KIC-ambiguous')
  if v['FlagCMD']=='Photometric_Binary' or v['FlBinUnion']=='1'or v['FlWDS']=='1':problem.append('binary-catalog')
  if k in ebids:problem.append('eclipsing')
  if any(z['tic_id']=='TIC '+a['TIC']or z['gaia_dr3_id'].split()[-1:]==[r['GaiaDR3']] for z in ps):problem.append('NEA-ps')
  if float(b['margin'])<12 or b['aligned']:problem.append('detector-margin')
  if not (r['agrees']==r['tm_ok']=='1'and float(r['kp_sep'])<1.25 and r['tic_tm'].lstrip('J')==a['2MASS']):problem.append('association')
  ne=[z for z in fields if z['host']==k and z['science']=='0']
  near=min([float(z['sep_min'])for z in ne]+[250.])
  if near<6.0:problem.append('close-source')
  if any(z['kinematic']=='1'for z in ne):problem.append('comoving')
  if any(float(z['sep_min'])<12 and float(z['deltaG'])<1. for z in ne):problem.append('bright-source')
  if any(float(z['sep_min'])<20 and float(z['deltaG'])< -1.5 for z in ne):problem.append('crowded')
  if not all(a[j]for j in ['Teff','Rad','Mass']):problem.append('no-TIC-fit')
  dist=1000./float(v['plxc']);MK=float(r['Ksmag'])-5*math.log10(dist/10.)-.114*float(v['ExtA0']or 0.)
  mann=1.9515-.352*MK+.01680*MK**2 if 4.6<MK<9.8 else None
  R=float(r['Rad']);M=float(r['Mass']);T0=float(r['Teff'])
  modes={'Berger':zone(T0,R,M,float(r['lum'])),'TIC':zone(*[float(a[j]or 0)for j in ['Teff','Rad','Mass','Lum']]),'DR25':zone(*[float(r[j]or 0)for j in ['teff','radius','mass']]),'Mann':zone(T0,mann,M)}
  for label,w in modes.items():
   if not w:continue
   if label in ('TIC','Mann')and abs(w[3]/R-1.)>.18:problem.append(label+'-radius')
   evaluations.append(dict(KIC=k,source=label,T=w[2],R=w[3],M=w[4],L=w[5],rv=w[0],em=w[1]))
  if not mann:problem.append('MKs-outside')
  preferred=[w for h,w in modes.items()if w and h!='DR25']
  lo=max(w[0]for w in preferred);hi=min(w[1]for w in preferred)
  if hi<lo*1.5:problem.append('narrow-HZ')
  signal=float(r['z1']);rank=scores[k]+.35*scenarios[k]
  cuts.append(dict(KIC=k,TIC=r['TIC'],GaiaDR3=r['GaiaDR3'],tm=r['tic_tm'],ra=r['ra'],dec=r['dec'],pmra=r['pmra'],pmdec=r['pmdec'],preflight=' '.join(problem),score=rank,z1=signal,T=T0,R=R,M=M,MK=MK,mann=mann,lo=lo,hi=hi,sep=near,status=v['FlagCMD'],TESS_prior=q['tess_flag'],stars=len(ne),ranked=int(not problem),train=r['train'],test=r['test']))
 cuts.sort(key=lambda q:-q['score'])
 write(D/'screen.csv',cuts);write(D/'estimates.csv',evaluations)
 print('cuts',collections.Counter(j for v in cuts for j in v['preflight'].split()))
 usable=[v for v in cuts if not v['preflight']];print('retained',len(usable),'TESS overlap',sum(int(v['TESS_prior'])for v in usable))
 print('train',sum(len(v['train'].split())for v in usable),'test',sum(len(v['test'].split())for v in usable))
 print('ids',' '.join(v['KIC']for v in usable))
 for v in usable[:8]:print(v['KIC'],v['TIC'],round(v['R'],3),round(v['lo'],2),round(v['hi'],2),round(v['score'],6))
if __name__=='__main__':
 T=D.parent;main()
