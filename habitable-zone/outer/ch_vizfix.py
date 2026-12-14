"""VizieR TSV layout adapter. Same URL, expected BJD set, units and signed fit as the registered reader.
The live service prepends recno on full queries. The published zero-row schema returned no recno.
The original reader and failed receipt remain unchanged.
"""
import sys,json
from ch_rvread import ESP_URL,R,T,read,requests,row,sha,check,save,analyze,put,encode,now
def fetch():
    r=requests.get(ESP_URL,timeout=(10,50));r.raise_for_status()
    content=[x for x in r.text.splitlines()if x.strip()and not x.startswith('#')]
    fields=[q.strip()for q in content[0].split('\t')];units=[q.strip()for q in content[1].split('\t')]
    byname=dict(zip(fields,units))
    if [byname[x]for x in ('BJD','RV','e_RV')]!=['d','m/s','m/s']:raise ValueError('unsupported units')
    data_sha=sha(('\n'.join(content)+'\n').encode())
    expect={float(x['mid_bjd_tdb']):x for x in read(R/'exposures.csv')if x['role']=='primary'}
    rows=[]
    for values in content[3:]:
        a=dict(zip(fields,values.split('\t')))
        t=float(a['BJD']);meta=expect.pop(t)
        rows.append(row(T,'ESPRESSO',meta['id'],t,a['RV'],a['e_RV'],'ESPRESSO_VIZIER',data_sha,ESP_URL))
    if expect or len(rows)!=33:raise ValueError('unmatched ESO/VizieR epochs')
    return rows,dict(raw_sha=sha(r.content),table_sha=data_sha,header=fields,units=units)
def go(code):
    check(code);begin=now();out=R/'out';out.mkdir(exist_ok=True)
    if (out/'vizier.json').exists():raise FileExistsError('preserve the first successful read')
    rows,meta=fetch();save('out/vizier.csv',rows)
    result=analyze(T,rows,'ESPRESSO_VIZIER')
    put(out/'vizier.json',encode(dict(lock=code,begin=begin,utc=now(),metadata=meta,result=result)))
    print('nights',result['nights'],'pass',result['qualified'])
    for k,v in result['models'].items():print(k,round(v['k_ms'],3),round(v['err_ms'],3),round(v['z'],3),v.get('sign_flip_p'))
    print('control',result['positive_control']['z'])
if __name__=='__main__':go(sys.argv[1])
