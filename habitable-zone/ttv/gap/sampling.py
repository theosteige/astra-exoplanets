from design import *
def unit(*args):return int(sha(repr(('Gap Q 2026 pair v1',*args)).encode())[:13],16)/16**13
def plans():
 r=sorted(rows(D/'roster.csv'),key=lambda v:float(v['pred16_train']))
 out=[]
 # One synthetic pair per object on the same discovery baseline including known-host masks.
 for block,v in enumerate(r):
   rad=[2.4,1.6,1.0][block%3]
   k=int(v['KIC']);R=float(v['R']);M=float(v['M'])
   p=min(float(v['pmax'])*.98,float(v['P'])*(1.04+.79*unit(k,'p')));e=800.+p*(unit(k,'e')-.5)
   assert float(v["pmin"])<p<float(v["pmax"])
   b=.08+.73*unit(k,'impact');a=(M*(p/365.256)**2)**(1/3)/(.00465047*R)
   rr=.0091577*rad/R
   width=float(p/math.pi*math.asin(math.sqrt(((1.+rr)**2-b*b)/(a*a-b*b))))
   nominal=float(v['pred16_train'])*(rad/1.6)**2*((1.16*float(v['P']))/p)**.4
   out.append(dict(KIC=k,stratum=block,Rp=rad,rr=rr,P=p,E=e,b=b,a=a,d=width,nominal=nominal))
 assert len(out)==len(set(x['KIC']for x in out))==len(r)
 return out
if __name__=='__main__':
 v=plans()
 (D/'injection_plan.json').write_text(json.dumps(dict(signs=[1,-1],sampling=digest(D/'sampling.py'),detector={n:digest(D/n)for n in ['discovery.py','filtering.py','detect.py','pairs.c','injections.py']},plans=v),indent=1)+'\n')
 print('Pairs',len(v))
