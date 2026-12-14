"""Detector projection for nominally extra TIC 332477926 TESS coverage."""
from tt_roster import *
try:import tess_stars2px as t2p
except ImportError:
    import sys
    sys.path.insert(0,str(H/'.deps'));import tess_stars2px as t2p
def run():
    x=next(q for q in read(V/'positions.csv')if q['tic']=='332477926')
    data=json.loads((V/'footprints.json').read_bytes());out=[]
    for r in data['footprints']:
        s,c,d=[int(r[k])for k in ['sector','camera','ccd']]
        q=t2p.TESS_Spacecraft_Pointing_Data(trySector=s);f=q.fpgObjs[0]
        _,_,_,u,v,l=f.radec2pix_nocheck_single(float(x['ra']),float(x['dec']),c-1,d-1)
        row=dict(sector=s,camera=c,ccd=d,col=u+45.,row=v+1.,edge=min(u,2047.-u,v,2047.-v),extra=int(s in data['extra']))
        out.append(row)
        if row['extra']or row['edge']<5.:print(row)
    write(V/'detector.csv',out)
if __name__=='__main__':run()
