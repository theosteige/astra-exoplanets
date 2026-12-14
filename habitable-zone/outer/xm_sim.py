"""Synthetic signed astrophysical input check on approved dates only."""
from xm_scan import *
def simulator(sign):
    rng=np.random.default_rng(SEED)
    ps={G12:26.827,G35:13.271,G97:47.271,L31:9.092}
    v=defaultdict(list)
    for x in desired():
        t=num(x['bjd']);name=x['host'];P=ps[name];tag=x['tag']
        known={G35:71.84,G97:15.11,L31:23.4,G12:.67}[name]
        y=known*signature(name,np.array([t]))[0]+sign*K(7.,P,MSTAR[name])*np.sin((t-EPOCH)*2*np.pi/P+1.2)
        if name==G35:y+=28.*orbit(np.array([t]),2354.,tp_from_tc(2457339.,2354.,.089,50.),.089,50.)[0]
        err={G12:.65,G35:1.1,G97:.45,L31:2.5}[name];y+=rng.normal()*err
        if tag=='dr1':
            row=dict(object=CAR[name],bjd=x['bjd'],a_rv=y,err_a_rv=err,rv=y+.1,err_rv=err,spec_flag=0)
            row.update({k:rng.normal()for k in ACT['VIS']})
        elif tag=='g12o':row=dict(recno=x['id'],BJD=x['bjd'],Inst=x['label'],RV=y,e_RV=err,Ha=rng.normal(),e_Ha=.1,RVout='0',Haout='0')
        elif tag=='l3154':row=dict(recno=x['id'],BJD=x['bjd'],RV=y,e_RV=err)
        elif tag=='l3154i':
            row=dict(recno=x['id'],BJD=x['bjd'])
            row.update({k:rng.normal()for k in PUBFIELDS[tag].split()[2:]})
        else:raise ValueError(tag)
        v[tag].append(row)
    table=assess(v,31)
    out=[]
    for r,c in zip(table['summary'],table['control']):
        name=r['host'];f=next(q for q in table['peaks']if q['host']==name)
        measured_phase=f['phase']*2*np.pi
        direction=np.cos(measured_phase-1.2)*sign
        if abs(r['P']/ps[name]-1.)>.009 or direction<.80 or (c['required']and not c['ok']):raise ValueError((name,r['P'],direction,c))
        out.append(dict(host=name,sign=sign,injected_period=ps[name],mass=7.,fitP=r['P'],fitMass=r['msini'],direction=direction,controlK=c['signedK'],controlz=c['z']))
    return out
def simulations():
    return simulator(1)+simulator(-1)
if __name__=='__main__':
    s=simulations()
    if not LOCK.exists():write(XM/'simulation.csv',s)
    print('PASS',[(z['host'],z['sign'],round(z['fitP'],3),round(z['fitMass'],2))for z in s])
