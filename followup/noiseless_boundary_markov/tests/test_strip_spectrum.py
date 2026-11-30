import numpy as np
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from strip_spectrum import band_factors, strip_svd, special_momenta, compact_vector


def test_rational_slices_and_vectors():
    for m,ax,count in [(-1,1,1),(-1.5,1,0),(-.5,1,1),(-1,.7,1),(-1.5,.7,1),(-1,1.1,0)]:
        roots=special_momenta(m,ax)
        assert len(roots)==count
        for k in roots:
            for w in (1,2,5):
                fs=band_factors(m,ax,1,k,w,64)
                prob,vec=strip_svd(m,ax,1,k,w,64)
                assert np.all(np.sum(prob<1e-24,axis=1)==w-1)
                assert np.linalg.norm(fs[0]@fs[0].conj().T+fs[1]@fs[1].conj().T-np.eye(2*w))<1e-13
                if w>1:
                    for i,sgn in enumerate((1,-1)):
                        cv=compact_vector(m,ax,1,k,sgn)
                        assert np.linalg.norm(cv[0])>0
                        for j in range(w-1):
                            tmp=np.zeros((w,2),complex);tmp[j:j+2]=cv
                            assert np.linalg.norm(fs[i].conj().T@tmp.ravel())<2e-13


def test_width_two_simple_touch_and_tangent():
    for m,power in [(-1,8),(-.5,4)]:
        ky=special_momenta(m)[0]
        e=[strip_svd(m,1.,1,ky+q,2,96)[0][0,0] for q in (.003,.006)]
        assert abs(np.log2(e[1]/e[0])-power)<.08
