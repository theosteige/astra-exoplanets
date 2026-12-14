"""Gaia DR3 stellar parameters and positions only. No epochs, spectra or photometry."""
from dp_static import *
DST=DP/'sky'
def protocol():
    p=Path('../rv_south/protocol/protocol_and_split_lock.json')
    a=json.loads(p.read_bytes(),parse_float=str,parse_int=str)
    cols='target_name ra_deg dec_deg gaia_source_id gmag ruwe dist_pc'.split()
    return [{k:x[k]for k in cols}for x in a['targets']]
def cone():
    s,=[x for x in protocol()if x['target_name']=='GJ367'];fields='Source RA_ICRS DE_ICRS pmRA pmDE Gmag Plx RUWE'.split()
    f=DST/'gj367.csv';m=DST/'gj367.json'
    if f.exists()or m.exists()or shutil.disk_usage('.').free<10*1024**3:raise ValueError('closed')
    DST.mkdir(exist_ok=True)
    q={'-source':'I/355/gaiadr3','-c':s['ra_deg']+' '+s['dec_deg'],'-c.rs':'64','-out':','.join(fields),'-out.max':'800','-out.form':'TSV'}
    h,b=get('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',q,55)
    if h.get('status')==200:
        r=[x for x in b.decode('utf-8-sig').splitlines()if x.strip()and not x.startswith('#')]
        if r and r[0].split('\t')==fields:
            j=next(n for n in [1,2]if set(''.join(r[n].split('\t')))<={'-'})
            a=[dict(zip(fields,(t.strip()for t in x.split('\t')),strict=True))for x in r[j+1:]]
            if len(a)>=800 or any(not x['Source'].isdigit()for x in a):raise ValueError('ID issue')
            write(f,a);h.update(digest=dig(f),n=len(a))
            print('DR3',len(a),[x for x in a if num(x['Gmag'])<15.5])
        else:print('header',r[:1])
    jwrite(m,h);print(h.get('status'),h.get('n'))
if __name__=='__main__':cone()
