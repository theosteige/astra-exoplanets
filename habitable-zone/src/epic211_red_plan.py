"""Define an external red-star control set without opening their observations."""
from epic211_calibration import *
from epic211_windows import frame
import requests,xml.etree.ElementTree as ET
from datetime import datetime,timezone
HERE=OUT/'red'
STORE=ACQ/'red'
CATS=['sample','nearby/sample','everest2/sample','latek/sample','precision/sample','optics/analog']
FILES=[TOP/'k2/design'/(c+'.csv')for c in CATS]+[TOP/'survey/hybrid/stars.csv.gz']
HOST=int(GID)
REG='1021'
PREFIX='Gaia/gdr4/Golden_sample/'
CDN0='https://cdn.gea.esac.esa.int/'
def sky(x,y):
    a,d=map(np.radians,(x,y))
    return np.c_[np.cos(d)*np.cos(a),np.cos(d)*np.sin(a),np.sin(d)]
def selection(f):
    cols='source_id ra dec phot_g_mean_mag bp_rp nu_eff_used_in_astrometry pseudocolour parallax pmra pmdec ruwe ipd_frac_multi_peak ipd_frac_odd_win ipd_frac_high_gof ipd_gof_harmonic_amplitude astrometric_excess_noise astrometric_params blended'.split()
    t=pq.ParquetFile(f).read(columns=cols,use_threads=False).to_pandas().set_index('source_id')
    assert HOST in t.index and t.index.is_unique
    xyz=sky(t.ra,t.dec)
    t['sep']=cKDTree(xyz).query(xyz,k=2)[0][:,1]*206264.806
    keep=t.phot_g_mean_mag.between(13.4,15.95)&t.bp_rp.between(1.98,3.30)&t.ipd_frac_multi_peak.eq(0)&t.ipd_frac_odd_win.lt(4)&t.ruwe.between(.8,1.17)&t.astrometric_excess_noise.lt(.18)&(t.sep>4.)
    a=t[keep&~t.index.isin(frame().index)].copy()
    xyz=sky(a.ra,a.dec)
    protect=[]
    for path in FILES:
        x=pd.read_csv(path,low_memory=False)
        if 'ra16' in x:x=x.rename(columns={'ra16':'ra','dec16':'dec'})
        x=x[['ra','dec']].dropna()
        protect.append(sky(x.ra,x.dec))
    z=np.vstack(protect)
    a['protected_sep']=cKDTree(z).query(xyz)[0]*206264.806
    a=a[a.protected_sep>300.].copy()
    a['case']=['audit'if int(hashlib.sha256(('211_red_v1_'+str(i)).encode()).hexdigest()[:8],16)%3==0 else 'learn' for i in a.index]
    assert HOST not in a.index
    return a.sort_index()
def listfiles(tag):
    prefix=PREFIX+tag+'GoldenSample/'
    r=requests.get('https://gaia-dr4.eu-1.cdn77-storage.com/',params={'prefix':prefix+'data/region='+REG+'/'},timeout=(12,55))
    r.raise_for_status()
    d=ET.fromstring(r.content); files={}
    assert d.findtext('{*}IsTruncated','false')=='false'
    for c in d.findall('{*}Contents'):
        key=c.findtext('{*}Key')
        if key.endswith('.parquet'):
            files[key[len(prefix):]]=dict(url=CDN0+key,size=int(c.findtext('{*}Size')))
    assert files
    with requests.get(CDN0+prefix+'_MD5SUM.txt',stream=True,timeout=(12,90))as q:
        q.raise_for_status()
        want=set(files)
        for line in q.iter_lines():
            row=line.decode().strip().split()
            if len(row)!=2:continue
            part=row[1].lstrip('./')
            if part in want:
                files[part]['md5']=row[0];want.remove(part)
            if not want:break
    assert not want and all(len(t['md5'])==32 for t in files.values())
    return list(files.values())
def verify():
    s=HERE/'plan.sha256'
    for l in s.read_text().splitlines():
        h,n=l.split(maxsplit=1)
        assert sha(HERE/n)==h,n
    return pd.read_csv(HERE/'roles.csv',index_col='source_id')
def main():
    HERE.mkdir(exist_ok=True,parents=True)
    z=HERE/'plan.sha256'
    if z.exists():
        print('verified',len(verify()),sha(z));return
    src=read_file(*read_paths()[0])
    a=selection(src)
    a.to_csv(HERE/'roles.csv',float_format='%.13g')
    print(a.groupby('case').size(),flush=True)
    files={}
    for k in ['EpochImage','XpEpochSpectrum']:
        p=HERE/(k+'.json')
        if not p.exists():p.write_bytes(emit(listfiles(k)))
        v=json.loads(p.read_bytes())
        print(k,len(v),sum(x['size']for x in v),flush=True)
        files[k]=v
    record=dict(utc=now(),source=sha(src),roster=int(len(a)),audit=sum(a.case=='audit'))
    (HERE/'design.json').write_bytes(emit(record))
    lock=FILES+[OUT/'control_catalog.csv',HERE/'plan.md',HERE/'roles.csv',HERE/'design.json',
        HERE/'EpochImage.json',HERE/'XpEpochSpectrum.json',Path(__file__).resolve()]
    z.write_text(''.join(f'{sha(p)}  {os.path.relpath(p,HERE)}\n' for p in lock))
    print('plan',sha(z))
if __name__=='__main__':main()
