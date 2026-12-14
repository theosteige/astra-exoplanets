"""Offline numeric identifier screen of three public archive snapshots.

This only returns matched IDs, member names, and digests. A negative result
cannot establish novelty. A positive fragment needs direct context review.
"""
from pathlib import Path
from collections import defaultdict
from zipfile import ZipFile
import argparse
import csv
import hashlib
import json
import re

from coherent_catalog import DEST as OUT
def read_rows(file):
    with file.open()as source:return list(csv.DictReader(source))
from nearby_catalog import pin

SOURCES={
    'H24033274':'https://doi.org/10.5281/zenodo.24033274',
    'Exofinder':'https://codeload.github.com/colindm/exofinder/zip/076f4e388afc5de00a04f6b646cc104c958dae32',
    'Skydex':'https://codeload.github.com/macrogrants/skydex/zip/9a5a2cb710f86f96baee990c3b489d8405b23264',
}


def digest(p):
    with p.open('rb') as stream:
        return hashlib.file_digest(stream,'sha256').hexdigest()


def index():
    terms=defaultdict(set)
    for x in [*read_rows(OUT/'sample.csv'),*read_rows(OUT/'controls.csv')]:
        for field in ('epic','tid','Gaia'):
            if x.get(field):
                terms[x[field].encode()].add((x['epic'],field))
        if x.get('tm_name'):
            raw=x['tm_name'].split('J')[-1]
            if len(raw)==16:
                for key in [raw,raw.replace('-','−'),raw.replace('-','_'),raw.replace('+','_')]:
                    terms[key.encode()].add((x['epic'],'2MASS'))
    # Published control alias, already excluded from all K2 discovery lists.
    terms[b'247458708'].add(('247458708','prior_control'))
    return terms


def main(paths):
    terms=index()
    pattern=re.compile(rb'[0-9]{8}(?:[+_\-]|\xe2\x88\x92)[0-9]{7}|[0-9]{6,}')
    reports={}
    for (key,url),path in zip(SOURCES.items(),paths):
        hits=[]
        count=total=0
        with ZipFile(path) as source:
            for entry in source.infolist():
                if entry.is_dir():
                    continue
                name=entry.filename
                content=source.read(entry)
                total+=len(content)
                count+=1
                for part,stream in [('name',name.encode()),('contents',content)]:
                    seen=set()
                    for match in pattern.finditer(stream):
                        token=match.group()
                        if token not in terms:
                            token=token.lstrip(b'0')
                        if token in seen or token not in terms:
                            continue
                        seen.add(token)
                        for epic,kind in sorted(terms[token]):
                            hits.append(dict(epic=epic,kind=kind,member=name,where=part,byte=match.start(),
                                             term=token.decode('utf-8','replace')))
        reports[key]=dict(url=url,sha256=digest(path),members=count,member_bytes=total,hits=hits)
        print(key,count,len(hits),len(set(x['epic']for x in hits)),flush=True)
    assert any(x['epic']=='247458708'for x in reports['Skydex']['hits'])
    report=dict(science=300,controls=2,prior_control='247458708',
                limits='Exact integer runs, optional zero padding and limited 2MASS variants. No PDF rendering, OCR, binary table parsing or interpretation of aliases or period.',
                catalogs=reports)
    dest=Path('findings/coherent')
    dest.mkdir(parents=True,exist_ok=True)
    pin(dest/'repository_ids.json',(json.dumps(report,indent=2,ensure_ascii=False)+'\n').encode())


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    for key in SOURCES:
        parser.add_argument(key,type=Path)
    data=parser.parse_args()
    main([getattr(data,key)for key in SOURCES])
