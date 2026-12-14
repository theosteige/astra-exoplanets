"""Table 1 only. Recheck Harvard and the official IDIA, NAOJ and China-VO source list."""
from tr_sites import *
def check():
    M.mkdir(exist_ok=True)
    old=read(F/'stars_trappist.csv.gz')
    sites=[('harvard','https://vizier.cfa.harvard.edu'),('idia2','https://vizier.idia.ac.za'),('naoj2','http://vizier.nao.ac.jp'),('china','http://vizier.china-vo.org')]
    for name,host in sites:
        dest=M/(name+'.json')
        if dest.exists():continue
        q={'-source':'J/MNRAS/497/3790/table1','-out':FIELDS['trappist'],'-out.max':'41'}
        info=dict(utc=now(),host=host,query=q);ep=host+'/viz-bin/asu-tsv'
        try:r=requests.get(ep,params=q,timeout=(18,75),headers={'User-Agent':'CoolHostArchiveStudy/1.0'},allow_redirects=False)
        except requests.RequestException as e:
            info['error']=type(e).__name__;jwrite(dest,info);print(name,info['error'],flush=True);continue
        info.update(status=r.status_code,nbytes=len(r.content),sha256=sha(r.content),url=r.url)
        if r.status_code==200:
            try:
                a=readout('trappist',r.content)
                info.update(same=sorted(a,key=lambda z:z['Number'])==sorted(old,key=lambda z:z['Number']),n=len(a),reference=dig(F/'stars_trappist.csv.gz'))
            except ValueError as err:
                info.update(error=type(err).__name__)
                error=[x[:200]for x in r.text.splitlines()if x.lower().startswith(('#error','##error','#warning','##warning'))]
                if error:info['service']=[re.sub(r'https?://\S+|(?:\d+\.){3}\d+','[endpoint]',v)for v in error[:5]]
        jwrite(dest,info);print(name,r.status_code,info.get('same'),len(r.content),info.get('service',''),flush=True)
        if (name!='harvard'and info.get('same'))or r.status_code==429:break
if __name__=='__main__':check()
