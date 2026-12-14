"""Additional exact searches for previous reports in DOI and Zenodo metadata."""
from datacite_match import series,TOP,json,sys
import re
def collect(n):
    entries=json.loads((TOP/f'reports/mixed{n}/targets.json').read_bytes())
    for tic,labels in entries.items():
        ids=[tic]
        for label in labels:
            x=re.fullmatch(r'(?:Gaia DR[234] |2MASS J|EPIC )(\d+(?:[+-]\d+)?)',label)
            if x and x[1] not in ids:ids.append(x[1])
        yield f'mix{n}tic{tic}',ids
if __name__=='__main__':
    for n in sys.argv[1:]:
        series(collect(n),True)

