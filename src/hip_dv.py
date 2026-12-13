"""Fetch single-sector official TESS Data Validation products relevant to the host."""
from hip_other import *
from lightcurves import links
import re
def querydv(sec):
    p=P/f'tesscurl_sector_{sec}_dv.sh.txt'
    content=document('https://archive.stsci.edu/missions/tess/download_scripts/sector/'+p.name[:-4],p,lambda x:b'curl' in x)
    lines=[x for x in content.decode().splitlines() if f'{164767175:016}' in x]
    for line in lines:
        u=line.split()[-1]
        name=u.split('/')[-1]
        if not re.fullmatch('tess[0-9A-Za-z._-]+',name):continue
        print(sec,name,flush=True)
        if sec==108 and name.endswith(('_dvs.pdf','_dvr.pdf','_dvt.fits','_dvm.pdf','_dvr.xml')):
            for url in links(164767175,sec,name)[:2]+[u]:
                try:
                    b=document(url,P/name,lambda x:x.startswith((b'SIMPLE',b'%PDF',b'<?xml')))
                    print('OK',len(b),flush=True)
                    break
                except Exception as e:print(str(e)[:118])
    if not len(lines):print(sec,'No target DV for that sector',flush=True)
if __name__=='__main__':print(parallel(querydv,[108,107,97,30,3],2))
