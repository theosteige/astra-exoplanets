"""Resolve two missing TIC numbers from stellar metadata only."""
from kp_schema import *
def run():
    hosts=[r for r in read(P/'hosts.csv')if r['role']=='science' and not r['tic']]
    for r in hosts:
        p=P/(r['id']+'_tic.json')
        if p.is_file():continue
        params=dict(ra=num(r['ra']),dec=num(r['dec']),radius=.06,columns='ID,ra,dec,pmRA,pmDEC,Tmag,GAIA,TWOMASS,Teff,rad,mass,HD,HIP',
              filters=[dict(paramName='Tmag',values=[dict(min=-5.,max=9.)])])
        opts=dict(service='Mast.Catalogs.Filtered.Tic.Position',params=params,format='json',page=1,pagesize=50)
        d,b=get('https://mast.stsci.edu/api/v0/invoke',dict(request=json.dumps(opts,separators=(',',':'))),25)
        if d.get('status')!=200:print('failure',d.get('status'));return
        z=json.loads(b)
        if z.get('status')!='COMPLETE':print(z.get('status'),str(z.get('msg'))[:195]);return
        print(r['host'],[(x.get('ID'),x.get('HD'),x.get('Tmag'))for x in z['data']])
        jwrite(p,dict(d,data=z['data']));time.sleep(1.)
if __name__=='__main__':run()
