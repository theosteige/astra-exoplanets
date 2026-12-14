"""Recheck only the 40 public star labels and HTML column names on the CDS-listed mirror."""
from tr_sites import *
def catalogue():
    if not json.loads((M/'china.json').read_bytes()).get('same'):raise ValueError('mirror')
    for scheme in ['https','http']:
        base=scheme+'://vizier.china-vo.org'
        src=base+'/viz-bin/asu-tsv';endpoint=M/('china_'+scheme+'.json')
        if endpoint.exists():continue
        info=dict(utc=now(),url=base)
        with requests.Session()as con:
            try:
                if scheme=='https':
                    q={'-source':'J/MNRAS/497/3790/table1','-out':FIELDS['trappist'],'-out.max':'41'}
                    r=con.get(src,params=q,timeout=(9,30),headers={'User-Agent':'CoolHostArchiveStudy/1.0'},allow_redirects=False)
                    info.update(status=r.status_code,nbytes=len(r.content),sha256=sha(r.content))
                    if r.status_code!=200:
                        jwrite(endpoint,info);print('status',scheme,r.status_code,flush=True)
                        if r.status_code==429:break
                        continue
                    old=read(F/'stars_trappist.csv.gz')
                    info['same']=sorted(readout('trappist',r.content),key=lambda z:z['Number'])==sorted(old,key=lambda z:z['Number'])
                    if not info['same']:raise ValueError('roster')
                else:info['same']=True
                r=con.get(base+'/viz-bin/VizieR-3',params={'-source':'J/MNRAS/497/3790/table2'},timeout=(12,35),headers={'User-Agent':'CoolHostArchiveStudy/1.0'},allow_redirects=False)
                orig=json.loads((F/'fields_times.json').read_bytes())['fields']
                names=[z['field']for z in fields(r.content)]
                info.update(schema_status=r.status_code,schema_hash=sha(r.content),labels=names,identical=names==[c['field']for c in orig])
                jwrite(endpoint,info);print(scheme,info['same'],r.status_code,names,flush=True)
                if r.status_code==429 or info['identical']:break
            except (requests.RequestException,ValueError)as e:info['error']=type(e).__name__;jwrite(endpoint,info);print(scheme,info['error'],flush=True)
if __name__=='__main__':catalogue()
