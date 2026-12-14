"""Availability only: metadata by sector and HTTP HEAD with never a FITS GET."""
import sys,json
import numpy as np
import pandas as pd
from pathlib import Path
from block19_catalog import sha,pin,emit,read
from fill_power import ROOT,OTHER
from acquire import stamp
import requests


def metadata(url,params,path,online):
    if path.is_file():
        record=json.loads(path.read_bytes())
        assert record['url']==url and record['params']==params
        return record
    assert online
    verb='HEAD'if params is None else 'GET'
    arrival=[]
    for i in range(2):
        entry={'utc':stamp()}
        try:
            if verb=='HEAD':
                assert url.startswith('https://stpubdata.s3.amazonaws.com/mast/hlsp/tglc/')and url.endswith('_llc.fits')
                with requests.head(url,allow_redirects=False,timeout=(8,15),stream=True)as res:
                    entry.update(status=res.status_code,bytes=res.headers.get('Content-Length'),etag=res.headers.get('ETag'))
            else:
                assert url=='https://mast.stsci.edu/tesscut/api/v0.1/sector'and set(params)=={'ra','dec'}
                with requests.get(url,params=params,timeout=(8,25),allow_redirects=False)as res:
                    entry.update(status=res.status_code)
                    if res.ok:
                        assert len(res.content)<100000 and res.content.lstrip().startswith(b'{')
                        entry.update(sha256=sha(res.content),results=res.json()['results'])
        except Exception as err:entry.update(error=type(err).__name__)
        arrival.append(entry)
        if entry.get('status')in (200,403,404)and 'error'not in entry:break
    record=dict(url=url,params=params,method=verb,attempts=arrival)
    pin(path,(json.dumps(record,indent=2)+'\n').encode())
    return record


def survey(online):
    folder=ROOT/'availability'
    if online:folder.mkdir(exist_ok=True)
    targets=read(ROOT/'static.csv')
    pos=pd.concat([read(v/'projected.csv')for v in (ROOT,OTHER)],ignore_index=True)
    stars=pd.read_csv(ROOT/'gaia/g3_0000.csv.gz',dtype={'source_id':str})
    result=[]
    for r in targets[targets.usable].itertuples():
        sep=3600.*np.hypot((stars.ra-r.ra16)*np.cos(np.deg2rad(r.dec16)),stars.dec-r.dec16)
        assert sep.min()<.01
        g=stars.iloc[sep.argmin()].source_id
        params={'ra':f'{r.ra16:.8f}','dec':f'{r.dec16:.8f}'}
        sector=metadata('https://mast.stsci.edu/tesscut/api/v0.1/sector',params,folder/(r.epic+'.json'),online)
        roles=sector['attempts'][-1].get('results',[])
        entries={(int(z['sector']),int(z['camera']),int(z['ccd']))for z in roles}
        for v in pos[pos.epic==r.epic].itertuples():
            s,c,h=v.sector,v.camera,v.ccd
            row=dict(epic=r.epic,tid=r.tid,dr3=g,sector=s,camera=c,ccd=h,col=v.col,row=v.row,
                     metadata=(s,c,h)in entries,coverage=' '.join(map(str,sorted(k[0]for k in entries))))
            if s<=55:
                stem=g[:14].zfill(16)
                folder_id='/'.join(stem[i:i+4]for i in range(0,16,4))
                url=(f'https://stpubdata.s3.amazonaws.com/mast/hlsp/tglc/s{s:04d}/cam{c}-ccd{h}/{folder_id}/'
                     f'hlsp_tglc_tess_ffi_gaiaid-{g}-s{s:04d}-cam{c}-ccd{h}_tess_v1_llc.fits')
                response=metadata(url,None,folder/(r.epic+'_'+str(s)+'.json'),online)
                last=response['attempts'][-1]
                row.update(url=url,head_status=last.get('status'),size=last.get('bytes'))
            print(r.epic,s,c,h,row['metadata'],row.get('head_status'),row.get('size'),flush=True)
            result.append(row)
    x=pd.DataFrame(result)
    emit(ROOT/'availability.csv',x)


if __name__=='__main__':survey('--online'in sys.argv)
