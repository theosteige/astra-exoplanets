"""Transport addendum only. Resolve archive-generated 303 to a staged cutout."""
from urllib.parse import urljoin,urlsplit
import threading,sys,requests
import frontier_release as R
class Staged(requests.Session):
    def get(self,url,**kw):
        assert kw['allow_redirects'] is False
        x=super().get(url,**kw)
        if x.status_code==303:
            loc=urljoin(url,x.headers['Location'])
            v=urlsplit(loc)
            assert v.netloc=='stpubdata.s3.amazonaws.com' and v.scheme=='https'
            assert v.path.startswith('/tess/public/staged_cutouts/') and v.path.endswith('.zip')
            return super().get(loc,**kw)
        return x
class Local(threading.local):
    def __init__(self):self.s=Staged()
def install():
    assert __debug__
    rec=R.registered(R.HERE/'transport.json')
    assert rec['binding']==R.hashf(R.LOCK)
    assert rec['adapter']==R.hashf(__file__)
    R.THREAD=Local()
if __name__=='__main__':
    install()
    R.acquire(sys.argv[1],int(sys.argv[2])if len(sys.argv)>2 else 220)
