"""Resolve missing TIC identifiers from the public MAST catalog, without opening observations."""
from ir_check import mast
from me_plan import *
def run():
    groups={r['tm']:r for r in catread('qualified.csv.gz')if not r['tic']};ids=sorted(groups)
    out=[];meta=[]
    for j in range(0,len(ids),10):
        names=ids[j:j+10]
        q=dict(service='Mast.Catalogs.Filtered.Tic',params=dict(columns='ID,ra,dec,pmRA,pmDEC,Tmag,GAIA,TWOMASS,Teff,rad,mass',filters=[dict(paramName='TWOMASS',values=names)]),format='json',page=1,pagesize=250)
        a,m,b=mast(q)
        if int(b['pagesFiltered'])>1:raise ValueError(b)
        for r in a:
            if r['TWOMASS']not in names:raise ValueError('unexpected identity')
            h=groups[r['TWOMASS']];d=sep(float(h['ra']),float(h['dec']),r['ra'],r['dec'])
            out.append(dict(tm=h['tm'],source_id=h['source_id'],tic=r['ID'],gaia_dr2=r['GAIA'],ra=r['ra'],dec=r['dec'],sep=d,tmag=r['Tmag'],sameDR2=str(r['GAIA'])==h['source_id']))
        meta.append(dict(receipt=m,paging=b));print(j,len(a),flush=True)
    write('tic.csv.gz',out);(M/'tic.json').write_text(json.dumps(meta,indent=2)+'\n')
    print('resolved',len(out),len({r['tm']for r in out}),sum(r['sameDR2']for r in out),'old TIC',sum(int(r['tic'])in cache()for r in out),flush=True)
if __name__=='__main__':run()
