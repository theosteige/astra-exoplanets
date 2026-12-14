"""Availability test of Gaia DR4 schema metadata only."""
from survey_metadata import *
params={'REQUEST':'doQuery','FORMAT':'csv','LANG':'ADQL','QUERY':"SELECT TOP 1 table_name FROM tap_schema.tables WHERE table_name='gaiadr4.gaia_source'"}
if __name__=='__main__':
 q=requests.get('https://gea.esac.esa.int/tap-server/tap/sync',params=params,timeout=(5,25))
 b=q.content
 row=dict(url=q.url,utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),http_status=q.status_code,sha256=digest(b),bytes=len(b),html=b'<html'in b[:500].lower(),text=b[:250].decode(errors='replace'))
 save(D/'dr4_status.json',row);print(row)
