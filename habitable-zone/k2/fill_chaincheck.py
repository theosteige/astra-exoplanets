"""Independent longer C5 sampling, kept separately from the short discovery chains."""
from fill_single_shape import chain,ROOT,read,emit,pd,np,sys,authorize


def run(digest):
    authorize(digest)
    summaries=[];diff=[]
    for i,key in enumerate(('mix','SAP','fcor','sff')):
        h,u,z=chain(key,62471103+391*i,walkers=48,steps=4700,burn=1500)
        p=ROOT/f'rep_{key}.csv.gz'
        emit(p,h)
        first=read(ROOT/f'shape_{key}.csv.gz')
        for col in ['epoch_bkjd','duration_d','rp_rstar','impact','ingress_fraction','in_aperture_ppm']:
            pooled=np.std(np.r_[first[col],h[col]])
            diff.append(dict(method=key,parameter=col,
              mean_drift=(h[col].mean()-first[col].mean())/pooled,
              median_drift=(h[col].median()-first[col].median())/pooled,
              short=first[col].median(),long=h[col].median(),scale=pooled))
        summaries.append(z)
        print(key,z['drift'],z['duration_d_50'],z['rp_rstar_50'],flush=True)
    emit(ROOT/'chaincheck.csv',pd.DataFrame(diff));emit(ROOT/'rep_summary.csv',pd.DataFrame(summaries))


if __name__=='__main__':run(sys.argv[1])
