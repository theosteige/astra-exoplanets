"""Static detector-sector feasibility for short-baseline host directions. No measurement access."""
from nv_base import *
Y=Path('sparsehosts')
def run():
    if (Y/'allocation.json').exists():raise ValueError('sealed')
    loc=Y/'geometry';loc.mkdir(exist_ok=True)
    a=read(Y/'comparison.csv.gz');out=[]
    for t in a:
        if t['guard']:continue
        tic=int(t['tic']);file=loc/(str(tic)+'.json')
        if not file.exists():
            ra,dec,x,y=[num(t[k])for k in ('ra','dec','sy_pmra','sy_pmdec')]
            u='https://mast.stsci.edu/tesscut/api/v0.1/sector'
            params=dict(ra='%.8f'%(ra+7.*x/3.6e6/np.cos(np.radians(dec))),dec='%.8f'%(dec+7.*y/3.6e6))
            d,b=get(u,params,30)
            if d.get('status')==200:
                q=json.loads(b)
                cols=[{k:int(r[k])for k in ('sector','camera','ccd')}for r in q['results']]
                jwrite(file,dict(origin=d,rows=cols))
            else:
                jwrite(file,dict(origin=d,error='geometry unavailable',rows=[]))
            time.sleep(1.2)
        v=json.loads(file.read_bytes());sec=sorted(set(x['sector']for x in v['rows']))
        two=[]if t['sectors']=='nan'else list(map(int,t['sectors'].split()))
        new=[s for s in sec if s not in two]
        r=num(t['st_rad']);m=num(t['st_mass']);p=num(t['pin']);h=1.8149*.8*r*(p/m)**(1./3)
        out.append(dict(host=t['hostname'],tic=tic,T=t['sy_tmag'],R=r,M=m,lo=p,hi=t['pout'],h=h,
              ppm16=1.e6*(1.6/r/109.076)**2,ppm25=1.e6*(2.5/r/109.076)**2,known=t['periods'],all=' '.join(map(str,sec)),
              two=' '.join(map(str,two)),ffi=' '.join(map(str,new)),n=len(sec),extra=len(new),expected=23.*len(sec)/p,missed=' '.join(map(str,sorted(set(two)-set(sec)))),
              status=v.get('error','ok'),inventory=t['inventory'],rv=t['rv']))
        print(tic,t['hostname'],sec,new,round(out[-1]['expected'],1),flush=True)
    if out:write(Y/'geometry.csv',out)
if __name__=='__main__':run()
