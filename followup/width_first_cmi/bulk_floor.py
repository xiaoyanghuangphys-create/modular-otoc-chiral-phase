"""Far-separation numerical-floor check for the exterior mutual information."""
import numpy as np
from bulk import MASSES, write
from bulk_tail import nodes,mutual_many

if __name__ == "__main__":
    rows=[]
    for m,ax,h,ny in [(m,1.,24,512) for m in MASSES]+[(-1.,.7,24,512),(-.5,1.,30,640)]:
        nx=96
        t,w=nodes(76 if h==30 else 72,8)
        seps=[96,128,160]
        mean=np.zeros((len(seps),2))
        for ix in range(nx//2+1):
            weight=(1 if ix in (0,nx//2) else 2)/nx
            mean+=weight*mutual_many(2*np.pi*ix/nx,m,ny,h,seps,t,w,.72,.00001,ax)
        for gap,(mi,rem) in zip(seps,mean):
            rows.append(dict(mass=m,ax=ax,h=h,gap=gap,remote_mutual=mi,remainder=rem))
        write("bulk_floor.csv",rows)
