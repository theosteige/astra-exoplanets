"""Published stellar rotation summaries only. No individual records of photometry or RV."""
from dt_static import *
from jr_dates import ENDPOINT,parse_tsv
def run():
    if (U/'time_lock.json').exists():raise ValueError('locked')
    dd=read(U/'dictionary.csv')
    for source,n,prefix in [('J/A+A/684/A9/tablec2',348,'Karmn'),('J/A+A/621/A126/rotper',142,'Karmn'),('J/ApJ/821/93/table1',1886,'2MASS')]:
        fields=[z['key']for z in dd if z['path']==source and (z['key']==prefix or re.fullmatch('Pbest|Per|Prot|ProtLit|P[0-9]+|r_Pbest|r_P[0-9]+',z['key']))]
        f=U/('rotation_'+source.rsplit('/',1)[-1]+'.csv.gz');g=f.with_suffix('.json')
        if g.exists():continue
        q={'-source':source,'-out':','.join(fields),'-out.max':n+1,'-out.form':'TSV'}
        h,b=get(ENDPOINT,q,50)
        if h.get('status')in (403,429):raise ValueError('cooldown')
        if h.get('status')==200:
            try:v=parse_tsv(b,fields)
            except Exception:
                jwrite(g,dict(h,head=[z for z in b.decode().splitlines()if z and not z.startswith('#')][:1]));continue
            if len(v)!=n:raise ValueError('count')
            save=[r for r in v if any(k in r[prefix]for k in ['11476+786','01340+655','01340099+6530537','11474143+7841283'])]
            if save:write(f,save)
            print(source,save,flush=True);h.update(records=n,kept=len(save),sha=dig(f)if save else None)
        jwrite(g,h);time.sleep(1.7)
if __name__=='__main__':run()
