"""Supplemental strictly released sightline totals only, excluding all active direction guards."""
from nr_gcns import *
def choose():
    a=read(N/'checked.csv')
    return [r for r in a if not r['block']and 'K2-'not in r['campaign'] and int(r['nights'])>=20 and r['cool']=='1']
def run():
    q=choose()
    assert len(q)==18 and not any('142944290'in r['tic']for r in q)
    out=[]
    for i in range(0,len(q),6):
        pts=q[i:i+6];conds=["1=CONTAINS(POINT('ICRS',s_ra,s_dec),CIRCLE('ICRS',%.7f,%.7f,0.0292))"%(num(x['ra16']),num(x['dec16']))for x in pts]
        for tag,limit in [('early','t_min<59945'),('recent','t_min>=59945')]:
            fields='instrument_name,obs_collection,target_name'
            sql="SELECT "+fields+","+COL+" FROM ivoa.ObsCore WHERE dataproduct_type='spectrum' AND calib_level>=2 AND instrument_name in ('HARPS','ESPRESSO','NIRPS') AND "+STRICT+" AND "+limit+" AND ("+' OR '.join(conds)+") GROUP BY "+fields
            data=getgroup('cones_%s_%02d'%(tag,i),sql)
            for row in data:
                sep,j=min((dist(sky(row),pos(x,2016.)),j)for j,x in enumerate(pts))
                if sep>106.:raise ValueError('invalid cone result')
                out.append(dict(central=pts[j]['target_name'],epoch=tag,**row,arcsec=sep))
            print(tag,i,len(data),flush=True)
            time.sleep(1.75)
    if out:write(N/'cones.csv',out)
if __name__=='__main__':run()
