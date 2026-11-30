"""Independent operator and covariance checks for the single-boundary representation."""
from pathlib import Path
import sys

import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from halfline_boost import ladder, projected_jacobi, halfline_rays


def test_boost_ladder_matches_padded_jacobi():
    for mass,k in [(-1.,.37),(-1.5,-.84),(-.5,1.37)]:
        xi,wp,wh=ladder([k],mass,14,160)
        val,r,p,h,residual=projected_jacobi(k,mass,64,256,8)
        weight=wp[0]**2+wh[0]**2
        for i in np.flatnonzero((r>1e-7)&(np.minimum(p,h)>1e-10)):
            j=abs(xi[0]-val[i]).argmin()
            assert abs(xi[0,j]-val[i])<3e-12
            assert abs(weight[j]-r[i])<2e-13
            assert abs(wp[0,j]**2/weight[j]-p[i])<2e-13
            assert residual[i]<1e-10
        assert abs(np.sum(weight)-1)<1e-12


def test_boost_direct_fiber_one_point_and_static_unitary():
    k=.63
    m=-.5
    _,pm,hm=ladder([k],m,16,256)
    x=2*np.pi*np.arange(256)/256
    a=m+np.cos(k)
    e=np.sqrt(1+a*a+2*a*np.cos(x)+np.sin(k)**2)
    direct=.5*(1-(a+np.cos(x))/e)
    assert abs(np.sum(pm*pm)-direct.mean())<2e-14
    assert abs(np.sum(pm*pm+hm*hm)-1)<3e-14
    rows=halfline_rays(-1.,64,96,7,.317,[0],[-4,0,5])
    for r in rows:
        assert abs(complex(r['U_re'],r['U_im'])-int(r['y']==0))<max(2e-12,r['du'])


def test_high_precision_cyclic_core_recovers_physical_orbital():
    import mpmath as mp
    from regular_boost import spectral_node
    k=.319
    with mp.workdps(39):
        high=spectral_node(mp.mpf(str(k)),64,2)
    en,log_weight,boost=high.T
    physical=np.exp(log_weight)*(1+(2*boost-np.sin(k))/(-1.5+np.cos(k)))**2/2
    _,p,h=ladder([k],-1.5,2,192)
    np.testing.assert_allclose(physical,p[0]**2+h[0]**2,atol=1e-13)
    np.testing.assert_allclose(en,2*(np.log(h[0])-np.log(p[0])),atol=3e-10,rtol=1e-10)
