"""Propagate only previously fitted TESS discovery models. No external series."""
from tt_view import *
G=V/'ground';NSTART=-180;NEND=120
def run():
    if (G/'lock.json').exists():raise FileExistsError('frozen')
    row,blocks=get_inputs();q,x=best()
    d=surface(blocks,float(q['width']),float(q['ingress']));pdc=curve(d);orig=estimate(pdc,x)
    base=read(V/'examples.csv');forecast=[];unseen=[]
    for rep in base:
        before=-NSTART+1;after=NEND+1
        tr,b2,tilt=trajectory(rep,tilt=3.,before=before,after=after)
        assert min(tr)<=NSTART and max(tr)>=NEND
        dy=np.array([tr[n][0]for n in d.n]);solution=fit_fixed(pdc,dy,orig.shift)
        for n in range(NSTART,NEND+1):
            y,im,v,h=tr[n];offset=solution.coeff[0]+solution.coeff[1]*n/60.+y
            forecast.append(dict(index=rep['index'],n=n,dynamic_min=y,offset_min=offset,impact=im,velocity_per_min=v,point_width_min=h))
        unseen.append(dict(index=rep['index'],p1=P+solution.coeff[1]/(1440.*60.),p2=float(rep['R'])*(P+solution.coeff[1]/(1440.*60.)),mass=rep['mass'],inclination=90.-tilt,outer_i=87.,min_b2=b2,intercept=solution.coeff[0],slope60=solution.coeff[1],delta=solution.gain-orig.score))
        write(G/'propagation.csv.gz',forecast);write(G/'model_list.csv',unseen)
        print(rep['index'],'inclined',len(tr),round(b2,3),round(solution.gain-orig.score,3),flush=True)
if __name__=='__main__':run()
