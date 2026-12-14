"""Cross-match the HWO candidates to TIC/Gaia releases and previous observation rosters."""
from ma_guard import *
from hw_inventory import HW
import ma_guard
EXTRA={'10700':'tau Ceti|HD10700|GJ 71|HIP 8102','20794':'GJ 139|HIP 15510','32147':'Gl183|GJ183|HIP 23311','95735':'GJ 411|Gl411|HIP 54035|TIC 353969903','136352':'nu02 Lup|nu2 Lup|HD136352|TOI-2011','166620':'HIP 88972|HR6806','185144':'sig Dra|sigma Dra|GJ 764|HIP 96100','190248':'del Pav|delta Pav|GJ 780','192310':'HIP 99825|HD192310|GJ 785','201092':'61 Cyg B|61CygB|GJ 820 B|Gl 820B|HIP 104217','217987':'GJ 887|Gl887|HIP114046','219134':'HIP 114622|Gl 892|GJ 892'}
def hosts():
    if (HW/'stars.csv').exists()or(HW/'time_lock.json').exists():raise ValueError('locked')
    samples=read(HW/'table3.csv');limit=read(HW/'table9.csv');known=read(HW/'table6.csv')
    assert len(samples)==141 and len(limit)==120 and len(known)==109 and sum(num(x['nRV'],0.)for x in samples)==35794
    ids={x['HD']for x in limit if num(x['MpIHZ'])<=10.0}|{'166620'}
    if set(EXTRA)!=ids:raise ValueError('targets')
    loc=H/'data/index/local.parquet';pd={z['tic_id']:z for z in read('quiet/defaults.csv.gz')};stars=[]
    for r in samples:
        k=r['HD']
        if k not in ids:continue
        m,=[zz for zz in limit if zz['HD']==k];ra=num(r['_RA']);d=num(r['_DE'])
        rows=pq.read_table(loc,columns='tic source_id ra16 dec16 pmra pmdec tmag name_2mass ruwe parallax ipd_frac_multi_peak'.split(),filters=[('ra16','>',ra-.15),('ra16','<',ra+.15),('dec16','>',d-.15),('dec16','<',d+.15),('tmag','<',9.)],use_threads=False).to_pylist()
        candidates=[(float(angle(x,ra,d,2000.)),x)for x in rows if angle(x,ra,d,2000.)<.5]
        if len({x['source_id']for _,x in candidates})!=1:raise ValueError('sky '+k)
        sep,row=min(candidates,key=lambda y:y[1]['tic'])
        s=pd.get('TIC '+str(row['tic']),{})
        names=[r['OName1'],r['OName2'],s.get('hostname'),EXTRA[k],k]+['TIC '+str(x['tic'])for _,x in candidates if x['tic']!=row['tic']]
        star=dict(hostname='HD '+k,target_name='HD '+k,hd_name='HD '+k,hip_name=s.get('hip_name',''),aliases='|'.join(x for x in names if x),hd=k,ra=row['ra16'],dec=row['dec16'],sy_pmra=row['pmra'],sy_pmdec=row['pmdec'],sep=sep,teff=r['Teff'],nRV=r['nRV'],instruments=r['Inst'],MI=m['MpIHZ'],MM=m['MpMHZ'],MO=m['MpOHZ'],pmin_yr=m['PerIHZ'],pmax_yr=m['PerOHZ'],priors=';'.join(z['Per']+' '+z['Class']for z in known if z['HD']==k),**row)
        stars.append(star)
    write(HW/'stars.csv',stars)
    print(len(stars),max(x['sep']for x in stars),flush=True)
def audit():
    ma_guard.M=HW
    old=xm_history.main
    def allstars():
        xm_history.CHOSEN=[r['hostname']for r in read(HW/'stars.csv')];old()
    xm_history.main=allstars
    ma_guard.inventory()
if __name__=='__main__':
    if sys.argv[1]=='stars':hosts()
    elif sys.argv[1]=='audit':audit()
    else:raise ValueError('scope')
