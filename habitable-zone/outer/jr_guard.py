"""Names and directions only. No dates or measurements in any index selection."""
from ma_guard import *
from jr_lit import J
import ma_guard
CHOICES={'GJ 4274':'GJ4274|Gl 4274|J22231-176|TIC 471012250',
 'Gl 410':'GJ 410|Gliese 410|Gl410|J11026+219|HD95650|HIP53985',
 'Gl 388':'AD Leo|AD Leonis|GJ 388|Gliese 388|J10196+198|Gl388|HIP 51129',
 'AU Mic':'AU Microscopii|GJ 803|Gl 803|HD197481|AUMic',
 'GJ 1148':'Gl 1148|GJ1148|HIP57050|J11417+427',
 'TOI-4860':'TOI4860','LTT 1445 A':'LTT1445A|LTT 1445|TOI-455|HIP14101',
 'Ross 176':'Ross176'}
def stars():
    f=J/'stars.csv'
    if f.exists()or (J/'time_lock.json').exists():raise ValueError('sealed')
    cats=read('quiet/defaults.csv.gz')+read('north/hosts.csv.gz')
    rows=[];gaia=H/'data/index/local.parquet'
    for n,other in CHOICES.items():
        s=[x for x in cats if x['hostname']==n]
        if n=='Gl 388':
            t=next(x for x in read('spirou/guard.csv')if x['target_name']=='Gl388')
            tic=int(t['tic']);sid=int(t['source_id']);m,r,te=map(num,[t['mass'],t['radius'],t['teff']]);rot=2.23;hd='';hip='HIP 51129';method='SP-GCNS'
        else:
            a=s[0];tic=int(a['tic_id'].split()[-1]);sid=int(a['gaia_dr3_id'].split()[-1]);m,r=map(num,[a['st_mass'],a['st_rad']]);te=next(num(z['st_teff'])for z in s if z['st_teff']);rot=num(a['st_rotp']);hd=a['hd_name'];hip=a['hip_name'];method='NEA'
        x=pq.read_table(gaia,columns='tic source_id ra16 dec16 pmra pmdec name_2mass ruwe tmag ipd_frac_multi_peak parallax'.split(),filters=[('source_id','=',sid)],use_threads=False).to_pylist()
        if not x:raise ValueError((n,tic,sid))
        candidates=[t for t in x if t['tic']==tic]
        if len(candidates)!=1:raise ValueError((n,tic,[t['tic']for t in x]))
        t=candidates[0];aliases=[other,'2MASS J'+t['name_2mass'],'TIC '+str(tic),'Gaia DR3 '+str(sid)]+['TIC '+str(v['tic'])for v in x if v['tic']!=tic]
        lo,inner,outer,hi=hz(r,m,te);pr=np.sqrt(lo*hi)
        periods='|'.join(sorted({q['pl_orbper']for q in s}))
        st=dict(hostname=n,target_name=n,ra=t['ra16'],dec=t['dec16'],sy_pmra=t['pmra'],sy_pmdec=t['pmdec'],hd_name=hd,hip_name=hip,tm=t['name_2mass'],aliases='|'.join(aliases),**t,method=method,st_mass=m,st_rad=r,st_teff=te,st_rotp=rot,pin=lo,pgh=inner,pmg=outer,pout=hi,K3=K(3.,pr,m),K10=K(10.,pr,m),periods=periods)
        if n!='Gl 388':
            delta=min(angle(t,num(a['ra']),num(a['dec']),y)for y in [2000.,2016.])
            if delta>3.5:raise ValueError((n,delta))
        else:delta=0.
        st['sep']=delta;rows.append(st)
        print(n,tic,sid,np.round([delta,lo,hi,st['K3'],st['K10']],3),len(x),flush=True)
    write(f,rows)
def audit():
    ma_guard.M=J
    base=xm_guard.extras
    def appended():
        yield from base()
        for name,path,cols in [('HW-control-mask','sporeshwo/stars.csv','tic source_id ra16 dec16 pmra pmdec'),('Kepler-relay','../ttv/relay/proposal.csv','KIC ra dec'),('Kepler-relay-field','../ttv/relay/field_guard.csv','KIC GaiaDR3 ra16 dec16 pmra pmdec')]:
            yield name,xm_guard.fieldlist(Path(path),cols.split())
    xm_guard.extras=appended
    prev=xm_history.main
    def allstars():
        xm_history.CHOSEN=[x['hostname']for x in read(J/'stars.csv')];prev()
    xm_history.main=allstars
    ma_guard.inventory()
if __name__=='__main__':
    if sys.argv[1]=='stars':stars()
    elif sys.argv[1]=='audit':audit()
    else:raise ValueError('scope')
