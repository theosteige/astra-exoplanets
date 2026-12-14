"""Definitions for public Gaia DR4 *catalog* metadata only."""
from pathlib import Path
import hashlib,json,re,datetime,requests,csv,io
P=Path(__file__).resolve().parent
D=P/'gaia'
def utc():return datetime.datetime.now(datetime.timezone.utc).isoformat()

import shutil,time
def limited(url,**kw):
 assert __debug__ and ('https://cdn.gea.esac.esa.int/' in url or url=='https://gaia-dr4.eu-1.cdn77-storage.com/')
 from static_margin import limit; limit()
 time.sleep(1.18)
 r=requests.get(url,allow_redirects=False,**kw)
 if r.status_code in (429,503):
  r.close();time.sleep(75)
  raise RuntimeError('catalog capped request')
 return r
