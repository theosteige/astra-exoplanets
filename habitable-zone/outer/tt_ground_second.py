"""Second-stage implementation and file-input seal. No direct data retrieval."""
from tt_ground_test import *
def run():
    check_forecast();dst=G/'second.json';assert not dst.exists()
    roster=read(G/'roster.csv');allowed=[r for r in roster if r['select']=='1']
    assert len(allowed)==63 and len(roster)==173
    assert not ARCH.exists() and not RES.exists()
    assert sum(r['potentially_unblinding']=='1'for r in roster)==28
    assert sum(r['potentially_unblinding']=='1'for r in roster if r['id']=='TT088')==0
    files=[G/f for f in ['lock.json','SECOND.md','files.csv','projected.json','redactions.csv','roster.csv','neighbor.json']]
    files+=[Path('tt_ground_'+f+'.py')for f in ['metadata','redactions','select','neighbor','parse','score','selftest','test','second']]
    d=dict(utc=utc(),forecast=FORECAST,remote=REMOTE,phase='ASCII target differential photometry on the exact 63 FOP IDs after second remote timestamp and parent audit clearance. No measurement access occurred during metadata projection.',n=len(allowed),ids=sorted(int(r['fid'])for r in allowed),files={str(f):sha(f)for f in files})
    dst.write_text(json.dumps(d,indent=2,sort_keys=True)+'\n')
    print('second',sha(dst),len(files)+1,'total',len(files)+len(json.loads((G/'lock.json').read_bytes())['files'])+1)
if __name__=='__main__':run()
