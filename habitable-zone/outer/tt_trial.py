"""Exploratory injection recovery on previously opened TESS cadences at displaced phases."""
from tt_fit import *
from tt_scan import prepare,gain,spectrum
def trial(r,seq,stars,phase,sign,amp,period):
    x=dict(r);p=float(x['period']);x['epoch_bjd']=float(x['epoch_bjd'])+phase*p
    depth=float(x['dep']);width=float(x['width']);ing=float(x['ing'])
    f=p/period
    signal=lambda n:amp*np.sin(n*2.*math.pi*f+.87)
    synthetic=[]
    for sec,t,y,sap,crowd in seq:
        n=np.rint((t+2457000.-x['epoch_bjd'])/p)
        shift=(t+2457000.-x['epoch_bjd']-p*n)*1440.-signal(n)
        w=np.clip(.5+(.5*width-abs(shift))/ing,0.,1.)
        v=w*(sign*depth*1.e-6)
        synthetic.append((sec,t,y*(1.-v),sap*(1.-min(1.,max(.1,float(crowd)))*v),crowd))
    g,ev=events(x,synthetic,stars)
    for e in ev:e.mat[::2]*=sign
    mode=template(g,ev);rows=eventrows(x,g,ev,mode)
    strict=[a for a in rows if int(a['strict'])]
    data=dict(id=r['id'],tic=r['tic'],name=r['name'],phase=phase,signal=sign,input_min=amp,input_day=period,events=len(ev),strict=len(strict),z=mode.z,bright=mode.reverse,best_day='',gain='',true_gain='',rmse='',free_match=0)
    if len(strict)>=6:
        b=prepare(strict);freq,res=spectrum(b);q=res[0]
        residual=b['y']-signal(b['n'])
        data.update(best_day=p/q['freq'],gain=q['improve'],true_gain=float(gain(b,f)[0]),rmse=float(np.std(residual)),free_match=int(abs(q['freq']-f)<.13*f and q['improve']>=16.))
    return data
def run():
    visits,stars=groups();out=[]
    for i,period,amp in [('TT088',1078.61,37.),('TT064',1114.,10.),('TT080',394.,4.),('TT108',2153.,5.)]:
        r=next(row for row in read(V/'fits.csv')if row['id']==i)
        t=r['tic'];seq=get_group(t,visits)
        for phase in [-.361,.259,.433]:
            for sign in [1,-1]:
                for a in [0.,1.,amp,-amp]:
                    x=trial(r,seq,stars[t],phase,sign,a,period);out.append(x)
        for x in [0.,1.,amp]:
            batch=[q for q in out if q['id']==i and abs(q['input_min'])==x]
            print(i,x,'tests',len(batch),'strict range',min(z['strict']for z in batch),max(z['strict']for z in batch),'match',sum(q['free_match']for q in batch),flush=True)
    write(V/'trial.csv',out)
if __name__=='__main__':run()
