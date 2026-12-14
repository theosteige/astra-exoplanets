"""Read-only verification of the completed return adjudication and comparison context."""
import sys,csv,json,gzip
from pathlib import Path
from interval17_guard import rows,digest,blob,pin,sha,S,R,TARGET
from interval17_freeze import PLAN,SEAL,AUTH,RECEIPTS,KEYS,verify
KEY='286f9dab8e42c8a001cc713588fd1a78391658899c25f8fc370716e49562331f'
COMMIT='b1b8c24c9bd07c9348ebf9b0ab8dc4188b28d2e7'
def audit():
    verify(KEY)
    auth=json.loads(AUTH.read_bytes())
    assert auth['registration']==KEY and auth['commit']==COMMIT and auth['seal']==digest(SEAL)
    records=json.loads(RECEIPTS.read_bytes());summary=json.loads((S/'decision.json').read_bytes())
    assert set(records)==set(summary)==set(map(str,TARGET))
    assert len(rows(S/'summary.csv'))==4
    print('Authority',auth['utc'])
    for e in TARGET:
        m=records[str(e)];a=summary[str(e)]
        assert set(m)==set(KEYS)
        for k,z in sorted(m.items()):
            first=z.get('start',z.get('time'));end=z.get('end',first)
            assert z['epic']==e and z.get('campaign',z.get('camp'))==17 and first>=auth['utc']and first<=end
            if k=='mission':assert z['details']['fields']==['TIME','SAP_QUALITY']
            print(e,k,first,end,z['size'],z['sha256'][:12])
        u=a['inventory'];print('Status',e,a['verdict'],'n',u['clean'],'sigma',u.get('sf'),'first last',u['start'],u['end'])
        if u['usable']:
            n=69 if e==TARGET[0]else 73
            sizes={p.stem.split('.')[0]:len(rows(p))for p in (S/str(e)).glob('*.csv.gz')}
            assert sizes==dict(phases=24,bins=n*12,windows=n*5,selected_events=10,offsets=99,phase_cells=n*99)
            for q in a['rows']:
                print('sign',q['sign'],*[k+'='+str(round(q[k],5))if q[k]is not None else k+'=None'for k in
               'index n shift z sff expected_z depth err coverage power p_family p_30 marginal nstrong drop wing nreset_free reset_free shuffle_rank shuffle_p shuffle_matched_n shuffle_matched_p shuffle_near_p secondary_z n_higher'.split()])
                print('gates',*[k+'='+str(q[k])for k in 'dominant consistent_depth shape robust local_pass supported shuffle_pass secondary_alert field_alert recovery'.split()])
                assert q['recovery']==(q['supported']and q['shuffle_pass']and not q['secondary_alert']and not q['field_alert'])
    print('Adjudication',digest(S/'decision.json'),'receipts',digest(RECEIPTS))
def package():
    assert (S/'RESULTS.md').is_file()
    files={PLAN,SEAL,Path('report_interval17.py')}|{p for p in S.rglob('*')if p.is_file()and p.name!='sha256.json'}
    pin(S/'sha256.json',blob({str(p):digest(p)for p in sorted(files)}))
    print(digest(S/'sha256.json'))
if __name__=='__main__':
    audit()
    if '--seal'in sys.argv:package()
