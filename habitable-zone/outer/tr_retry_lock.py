"""Bind error receipt and single retry's exact original projections."""
from tr_retry import *
if __name__=='__main__':
    if AMEND.exists():raise FileExistsError('sealed')
    files=[FAIL,DLOCK,Path('tr_retry.py'),Path('tr_retry_lock.py')]
    jwrite(AMEND,dict(utc=now(),allocation=DS,targets=list(D_KEYS),files={str(x):dig(x)for x in files},
        purpose='At least 120 seconds after initial 1,327-byte answer. Exact original first URL and remaining eight signed projections, one server response each with five seconds between calls. Same row/numerical checks and original scoring. Stop on any error or limit. Separate artifacts, no original overwrites.'))
    print(dig(AMEND),len(permit(dig(AMEND))))
