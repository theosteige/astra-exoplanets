"""Alternate public source for identical fields and dates after repeat unavailability."""
from tr_archive import *
if __name__=='__main__':
    if ALT.exists():raise FileExistsError('sealed')
    files=[AMEND,DATA/'08.json',Path('tr_sites.py'),Path('tr_checksites.py'),Path('tr_china.py'),Path('tr_archive.py'),Path('tr_archive_lock.py'),*sorted(M.glob('*.json'))]
    jwrite(ALT,dict(utc=now(),previous=PRE,queries=selectors(),files={str(k):dig(k)for k in files},purpose='CDS public mirror (http://vizier.china-vo.org per https://vizier.cds.unistra.fr/). Identical public target numbers, no authentication, redirects, credentials or private parameters. The 40 catalogue matches, eight labels, and all 57,056 HTTPS time and row identity projections must agree. One exact response each. Allow one same-query retry on transport exception. Stop on failure. Same scoring. Cleartext data would require independent secure corroboration for any lead.'))
    print(dig(ALT),len(files),len(validate(dig(ALT))))
