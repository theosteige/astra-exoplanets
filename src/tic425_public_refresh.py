"""Compare final live public target records with the reviewed source snapshot.

Run in the repository root. Metadata and counts only, retaining any changed
response locally for review. Never emit community users' personal information.
"""
from datetime import datetime,timezone
from pathlib import Path
import csv,io,hashlib,json,re,subprocess,time
P=Path('release/TOI-2215/checks/priority')
F=Path('ref/prior_scan')
out=Path('results/tic425561347/priority')
def digest(data):return hashlib.sha256(data).hexdigest()
def stamp():return datetime.now(timezone.utc).isoformat()
def fetch(url,file):
    assert url.startswith(('https://zenodo.org/api/records/24033274','https://exoplanetarchive.ipac.caltech.edu/',
                            'https://exofop.ipac.caltech.edu/tess/','https://arxiv.org/search/'))
    r=subprocess.run(['curl','--fail','--silent','--show-error','--location','--max-time','95',
       '--retry','2','--proto','=https','--proto-redir','=https',url],stdout=subprocess.PIPE,stderr=subprocess.PIPE)
    if r.returncode:raise RuntimeError('HTTP failure for '+file+' '+str(r.returncode))
    raw=r.stdout
    assert 5<=len(raw)<40_000_000
    t=F/'2215'/'refresh'
    t.mkdir(parents=True,exist_ok=True)
    (t/file).write_bytes(raw)
    return raw
def compare():
    result={}
    data={r['file']:r for r in json.loads((P/'manifest.json').read_text())}
    urls={k:data[k]['url']for k in ['ps.csv','nasa.csv','exofop.json','exofop.html','arx_0.html','arx_1.html']}
    for k in ('h24033274_README.md','h24033274_exoplanets_zenodo.zip'):
        urls[k]=json.loads((F/(k+'.json')).read_text())['url']
    urls.update({f'{k}.csv':f'https://exofop.ipac.caltech.edu/tess/download_{k}.php?sort={k}&output=csv'for k in ['toi','ctoi']})
    for file,url in urls.items():
        row=dict(utc=stamp(),url=url);result[file]=row
        try:
            b=fetch(url,file)
            row.update(sha256=digest(b),bytes=len(b))
            if file in data:row.update(same_sha256_as_reviewed=digest(b)==data[file]['sha256'])
            if file=='exofop.json':
                j=json.loads(b)
                old=json.loads((F/'2215'/file).read_bytes())
                row.update(files=len(j['files']),distinct_tags=len(set(z['ftag']for z in j['files'])),
                   TOIs=len(j['tois']),CTOIs=len(j['ctois']),changed_groups=[k for k in sorted(set(j)|set(old)) if j.get(k)!=old.get(k)],
                   attachment_changes=sorted({v['fid']for v in j['files']}^{v['fid']for v in old['files']},key=str))
                assert j['files'] and 'planet_parameters' in j
            if file in ('toi.csv','ctoi.csv'):
                rows=list(csv.reader(io.StringIO(b.decode('utf-8-sig'))))
                assert len(rows)>100 and 'TIC'in rows[0][0].upper()
                target=[r for r in rows if r and r[0].strip()=='425561347']
                row.update(records=len(rows)-1,target_rows=len(target),target_ids=[r[1]for r in target],
                    near_14d=sum(bool(re.search(r'(?<!\d)14\.24[45]',','.join(r)))for r in target))
            if file in ('ps.csv','nasa.csv'):
                rows=list(csv.DictReader(io.StringIO(b.decode('utf8'))))
                row.update(matches=len(rows),periods=[r.get('pl_orbper')for r in rows])
            if file.startswith('arx_'):
                text=b.decode(errors='replace')
                row.update(no_match_notice=bool(re.search("Sorry, your query|did not match any|no results",text,re.I)),
                       results=text.count('class="arxiv-result"'))
            if file=='exofop.html':row['literal_14d_mentions']=len(re.findall(rb'(?<!\d)14\.24[45]',b))
        except Exception as e:row['error']=str(e)[:80]
        print(file,{k:v for k,v in row.items()if k not in ['utc','sha256','url']},flush=True)
        time.sleep(1.)
    (out/'last_public_check.json').write_text(json.dumps(result,indent=2)+'\n')
    if any('error'in r for r in result.values()):raise ValueError('Review incomplete network checks')
if __name__=='__main__':compare()
