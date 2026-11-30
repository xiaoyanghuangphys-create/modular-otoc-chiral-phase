"""Connected Gaussian four-quarter parity contour for two boundary orbitals."""
import numpy as np


def connected(x,z,a,c,d=None,f=None):
    """x=2A_(1/4), z=2A_(3/4), a,d=parity means, c,f=doubled KMS moments."""
    d=a if d is None else d
    f=c if f is None else f
    x,z=np.asarray(x),np.asarray(z)
    quadratic=4*(a*d-c*f)*np.real(x.conj()*z)-2*(a*f+c*d)*(abs(x)**2-abs(z)**2)
    quartic=abs(x*x+z*z)**2
    return quadratic+quartic,quadratic,quartic


def kernel_allowance(x,z,err_x,err_z,a,c,d=None,f=None):
    """Triangle-inequality propagation conditional on complex kernel error radii."""
    d=a if d is None else d
    f=c if f is None else f
    bx,bz=np.abs(x),np.abs(z)
    dx2=err_x*(2*bx+err_x)
    dz2=err_z*(2*bz+err_z)
    dxz=bx*err_z+bz*err_x+err_x*err_z
    change=dx2+dz2
    return (4*abs(a*d-c*f)*dxz + 2*abs(a*f+c*d)*change
            + change*(2*np.abs(x*x+z*z)+change))
