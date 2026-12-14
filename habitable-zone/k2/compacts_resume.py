"""A dated transport-only retry for the seven early-campaign footprints outstanding on 14 Dec."""
from compacts_headers import ROOT,PLAN,SIZE,check,sha,blob,keep,decode,session,stamp
from compacts_storage import PLAN_HASH
from pathlib import Path
import time,shutil,sys,json
SUFFIX=(212650256,212656288,212651627,212654079,212625015,212627348,212630391)
NOTE=ROOT/'resume.json'
def prep(create=False):
    x=check(PLAN_HASH)
    assert tuple(a['epic']for a in x[74:])==SUFFIX and all(a['campaign']==6 for a in x[74:])
    y=[ROOT/'bounded'/f"{a['epic']}_{a['campaign']}.json"for a in x[:74]]
    y.extend(ROOT/'failures'/f'212650256_6_{i}.json'for i in (0,1))
    assert [json.loads(p.read_bytes())['status']for p in y[-2:]]==[503,400]
    info=dict(scope='Resume in original order. Same early C6 TPF primary URLs, first 24576 compressed bytes only. Up to two attempts per outstanding direction. Preserve first attempts, stop after a parse failure.',source=sha(Path(__file__).read_bytes()),plan=PLAN_HASH,outstanding=list(SUFFIX),prior={str(p):sha(p.read_bytes())for p in y})
    if create:
        assert len(list((ROOT/'bounded').glob('*.json')))==74 and not NOTE.exists()
        keep(NOTE,blob(dict(created=stamp(),**info)))
        print(sha(NOTE.read_bytes()))
    got=json.loads(NOTE.read_bytes());got.pop('created');assert got==info
    return x[74:]
def run(digest):
    x=prep()
    assert sha(NOTE.read_bytes())==digest and SIZE==24576
    for a in x:
        e=a['epic'];p=ROOT/'bounded'/f'{e}_6.json'
        if p.exists():continue
        for j in range(2):
            f=ROOT/'failures'/f'{e}_6_resume{j}.json'
            if f.exists():continue
            assert shutil.disk_usage('.').free>=10*2**30+1000000
            time.sleep(2.+j*4.)
            u=a['urls'][0]
            m=dict(epic=e,campaign=6,start=stamp(),url=u,resume=digest,plan=PLAN_HASH)
            try:
                with session().get(u,headers={'Range':f'bytes=0-{SIZE-1}','Accept-Encoding':'identity'},stream=True,timeout=(10,40),allow_redirects=False)as r:
                    m['status']=r.status_code
                    assert r.status_code in (200,206)and r.headers.get('Content-Encoding','identity').lower()=='identity'
                    if r.status_code==206:assert r.headers['Content-Range'].startswith('bytes 0-')
                    raw=r.raw.read(SIZE,decode_content=False)
                assert len(raw)==SIZE
            except Exception as exc:
                m['error']=type(exc).__name__;keep(f,blob(m));print('Transport error',e,m.get('status'));continue
            m.update(decode(raw,e,6));m['end']=stamp();keep(p,blob(m))
            print(e,m['bounds'],m['decoded_bytes'],flush=True);break
        if not p.exists():raise RuntimeError('Stop on failure')
if __name__=='__main__':
    if sys.argv[1]=='--freeze':prep(True)
    elif sys.argv[1]=='--check':prep()
    else:run(sys.argv[1])
