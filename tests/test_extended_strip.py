"""Check the oriented FFT quarter contour against direct plane-wave contraction."""
from pathlib import Path
import sys
import numpy as np
from scipy.special import expit

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"followup"/"extended_boundary_otoc"))
from strip import as_section, cyclic_lines, edge_modes, project
from wick import contour_blocks


def test_twisted_strip_contour_lines_and_orientation():
    n,ell,twist,s=48,4,.27,-2.7
    p=2*np.pi*(np.arange(n)+twist)/n
    h,u=edge_modes(p,-1.,2,32)
    occ,hole=expit(-h),expit(h)
    local=np.arange(ell)
    def basis(y):
        amplitude=u.transpose(0,2,1)[:,:,None,:]*np.exp(-1j*p[:,None,None,None]*y[None,None,:,None])
        return amplitude.reshape(n*h.shape[1],2*ell)/np.sqrt(n)
    direct=contour_blocks(occ.ravel(),h.ravel(),basis(local),basis(local+2*ell),s,holes=hole.ravel())
    d=local[:,None]-local
    def block(w,lag):
        return as_section(np.fft.ifft(project(u,w),axis=0),lag,twist)
    phase=np.exp(-1j*s*h)
    lines=cyclic_lines(block(np.sqrt(occ*hole),d),block(occ**.25*hole**.75*phase,d-2*ell),
                       block(occ**.75*hole**.25*phase,d-2*ell))
    for ij in direct:
        np.testing.assert_allclose(lines[ij],direct[ij],rtol=1e-11,atol=2e-13)
