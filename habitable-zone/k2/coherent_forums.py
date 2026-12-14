"""Retain exact public discussion permalink receipts without bulk forum posts."""
from pathlib import Path
from bs4 import BeautifulSoup
import json
from citizen_k2 import exact,read_metadata
from nearby_catalog import pin
from coherent_citizen import DEST


def main():
    a=json.loads((DEST/'discussions.json').read_bytes())
    rows=[]
    for forum in a['forums']:
        ids={k:v for k,v in forum.get('exact_bytes',{}).items()if v}
        if not ids:continue
        receipt,raw=read_metadata(forum['url'],False)
        if receipt['sha256']!=forum['sha256']:
            raise ValueError('Public page changed since the initial record')
        soup=BeautifulSoup(raw,'html.parser')
        for post in soup.select('li.comment'):
            for e,terms in ids.items():
                if not any(exact(t,post.decode())for t in terms):continue
                stamp=post.find('time')
                rows.append(dict(epic=e,linked=forum['url']+'#'+post.get('id',''),
                                 datetime=stamp.get('datetime')if stamp else None,
                                 digest=forum['sha256']))
    pin(DEST/'forum_links.json',(json.dumps(rows,indent=2)+'\n').encode())
    print('Permalinks',len(rows))


if __name__=='__main__':main()
