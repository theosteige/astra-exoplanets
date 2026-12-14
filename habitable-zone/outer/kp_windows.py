"""Aggregate non-reserved KPF target night counts. Do not retrieve dates."""
from kp_schema import *
COND="koaimtyp='object' and datlevel=0 and ra is not null and dec is not null and exptime>=30 and ((propint=18 and mjd_obs<60808) or (propint=12 and mjd_obs<60992) or (propint=6 and mjd_obs<61172) or (propint=0 and mjd_obs<61355))"
def run():
    q=read(P/'pool.csv');out=[]
    names=[x['targname']for x in q if not x['excluded'] and int(x['n'])>=25 and not x['targname'].lower().startswith(('k2-','epic','kepler-'))]
    assert all(re.fullmatch(r'[a-zA-Z0-9_+ .-]+',k)for k in names)
    for i in range(0,len(names),50):
        p=P/('night_%03d.csv'%i)
        if p.is_file():out.extend(read(p));continue
        chunk=names[i:i+50];s=','.join("'"+str(k)+"'"for k in chunk)
        req="SELECT targname,count(*) as n,count(distinct date_obs) as nights,max(mjd_obs)-min(mjd_obs) as span FROM koa_kpf WHERE "+COND+" and targname in ("+s+") GROUP BY targname"
        m,a=query(req,60)
        if not a:return
        if not set(x['targname']for x in a)<=set(chunk):raise ValueError('name selection')
        write(p,a);out.extend(a)
        jwrite(p.with_suffix('.json'),dict(m,extracted=dig(p)))
        time.sleep(1.55)
    print(len(out),'targets',sum(num(x['nights'])>=40 for x in out),'on at least forty dates',flush=True)
    write(P/'nights.csv',out)
if __name__=='__main__':run()
