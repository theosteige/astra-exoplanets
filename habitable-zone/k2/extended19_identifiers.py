"""Search frozen community records for listed aliases without reading any light curves."""
import argparse,collections,json,re
from pathlib import Path
from zipfile import ZipFile
from coherent_aliases import SOURCES,digest,read_rows,pin
from block19_catalog import sha
from extended19_guard import NEW as DEST
FOLD=DEST
ASSIGNMENT='7c9f5e65d3ac8cfa4672c025af84502e1c614884861392adb308edb3bafe4e5d'

REFERENCE=Path('findings/coherent/repository_ids.json')


def identifiers():
    path=DEST/'sample.csv'
    assert sha(path.read_bytes())==ASSIGNMENT
    terms=collections.defaultdict(set)
    for row in read_rows(path):
        for field in ['epic','tid','Gaia']:
            if row[field]:terms[row[field].encode()].add((row['epic'],field))
        alias=row['tm_name'].split('J')[-1]
        if len(alias)==16:
            for token in (alias,alias.replace('-','−'),alias.replace('-','_'),alias.replace('+','_')):
                terms[token.encode()].add((row['epic'],'2MASS'))
    terms[b'247458708'].add(('247458708','prior_control'))
    return terms


def run(paths):
    terms=identifiers();expected=json.loads(REFERENCE.read_bytes())['catalogs']
    pattern=re.compile(rb'[0-9]{8}(?:[+_\-]|\xe2\x88\x92)[0-9]{7}|[0-9]{6,}')
    results={}
    for (key,url),file in zip(SOURCES.items(),paths,strict=True):
        h=digest(file)
        assert h==expected[key]['sha256'] and url==expected[key]['url']
        hits=[];n=0
        with ZipFile(file)as source:
            for member in source.infolist():
                if member.is_dir():continue
                n+=1
                for site,blob in [('name',member.filename.encode()),('contents',source.read(member))]:
                    seen=set()
                    for m in pattern.finditer(blob):
                        token=m.group()
                        if token not in terms:token=token.lstrip(b'0')
                        if token in seen or token not in terms:continue
                        seen.add(token)
                        for epic,field in sorted(terms[token]):
                            hits.append(dict(epic=epic,field=field,member=member.filename,source=site,
                                             byte=m.start(),term=token.decode()))
        assert n==expected[key]['members']
        results[key]=dict(url=url,sha256=h,members=n,hits=hits)
        print(key,n,len(hits),'unique',sorted(set(q['epic']for q in hits)),flush=True)
    assert any(a['epic']=='247458708'for a in results['Skydex']['hits'])
    doc=dict(assignment=ASSIGNMENT,control='EPIC 247458708 public K2 positive only',sources=results,
        scope='Exact numeric aliases with optional zero padding and common 2MASS spelling variants in uncompressed bytes and file names. Positions, OCR, embedded archives and PDF text are outside this check. Identifier hits require review.')
    pin(FOLD/'identifiers.json',(json.dumps(doc,indent=2,ensure_ascii=False)+'\n').encode())


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    for key in SOURCES:ap.add_argument(key,type=Path)
    v=ap.parse_args()
    run([getattr(v,k)for k in SOURCES])
