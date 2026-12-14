"""Illustrative circular signal power using counts only. No observations or dates."""
from nv_base import *
M=Path('maunder')
def estimate():
    s,=read(M/'stars.csv');n,=read(M/'guard_cluster.csv')
    source=Path('../rv_coord/locks/prongF_cls_northern_lock.json')
    q=json.loads(source.read_bytes())
    t,=[a for a in q['stars']if str(a['CPS'])=='166620']
    keep=['CPS','SimbadName','mass','rad','teff','n_ep1_meta','n_ep2_meta','ep2_has_apf','ep2_insts']
    a={k:t[k]for k in keep}
    assert a['n_ep1_meta']==178 and a['n_ep2_meta']==179 and int(n['n_hr_nights'])==122
    rows=[]
    for rv in [.6,.9,1.2,1.5]:
        for hold in [0,30,50,60,70,90,122]:
            for mass in ['3ME','4ME','5ME','10ME','published_mean']:
                k=.60 if mass=='published_mean'else float(s['K3'])*int(mass[:-2])/3.
                d=np.sqrt(.5*((122-hold)/rv**2+178/2.**2))
                r=np.sqrt(.5*hold/rv**2)
                rows.append(dict(error_neid_ms=rv,error_cls_ms=2.,n_neid_D=122-hold,n_neid_R=hold,n_cls_D=178,n_cls_block=179,scenario=mass,K=k,z_D=k*d,z_R=k*r))
    return a,rows
if __name__=='__main__':
    t,r=estimate()
    if len(r)!=140 or (M/'sensitivity.csv').exists():raise ValueError('shape')
    write(M/'sensitivity.csv',r);write(M/'prior_cohort.csv',[t]);print(len(r))
