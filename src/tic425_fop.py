"""Additional follow-up files through the ExoFOP public download links."""
from multi_external import *
T=425561347
def collect():
    a=pd.read_csv(R/'submitted_files.csv')
    u=a[a.tic==T]
    q=u[u.fname.str.lower().str.endswith(('.tbl','.fits','.fits.fz'))]
    print(parallel(exofopfile,q.itertuples(index=False),2))
if __name__=='__main__':collect()
