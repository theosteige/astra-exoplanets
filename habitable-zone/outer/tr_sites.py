"""Compare the public 40-star table 1 at mirrors recommended by CDS. Never issue a table 2 query."""
from gx_public import *
R=Path('trappists');M=R/'mirrors'
HOSTS={'idia':'https://vizier.idia.ac.za','naoj':'https://vizier.nao.ac.jp'}
def compare():
    M.mkdir(exist_ok=True)
    old=read(F/'stars_trappist.csv.gz')
    for name,host in HOSTS.items():
        dest=M/(name+'.json')
        if dest.exists():continue
        q={'-source':'J/MNRAS/497/3790/table1','-out':FIELDS['trappist'],'-out.max':'41'}
        info=dict(utc=now(),host=host,query=q);ep=host+'/viz-bin/asu-tsv'
        try:r=requests.get(ep,params=q,timeout=(8,30),headers={'User-Agent':'CoolHostArchiveStudy/1.0'},allow_redirects=False)
        except requests.RequestException as e:
            info['error']=type(e).__name__;jwrite(dest,info);print(name,info['error'],flush=True);continue
        info.update(status=r.status_code,nbytes=len(r.content),sha256=sha(r.content),url=r.url)
        if r.status_code==200:
            try:
                a=readout('trappist',r.content)
                info.update(same=sorted(a,key=lambda z:z['Number'])==sorted(old,key=lambda z:z['Number']),n=len(a),reference=dig(F/'stars_trappist.csv.gz'))
            except ValueError as err:info.update(error=type(err).__name__)
        jwrite(dest,info);print(name,r.status_code,info.get('same'),len(r.content),flush=True)
        if info.get('same')or r.status_code==429:break
if __name__=='__main__':compare()
