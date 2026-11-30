"""Stable boundary spectral measures and connected parity OTOC of a QWZ strip."""
import numpy as np
from scipy.linalg.lapack import dgesdd, dgesvd

from hp_contour import connected, kernel_allowance


def real_occupied_factor(ky, width, nx, mass):
    """A real 2W by Nx factor of the occupied compression, for each ky.

    In the on-site gauge (1,i) the two kx signs are conjugate. Their two
    complex projector columns can be replaced by real cosine/sine columns.
    """
    if nx % 2 or nx < 2 * width:
        raise ValueError("nx must be even and at least twice the strip width")
    kx = np.pi * np.arange(nx//2+1)/(nx//2)
    cos_x, sin_x = np.cos(kx), np.sin(kx)
    sin_x[[0,-1]] = 0
    phase = np.exp(1j*np.outer(np.arange(width), kx))
    ky = np.asarray(ky)
    z = mass + np.cos(ky)[:,None] + cos_x[None,:]
    w = np.sin(ky)[:,None] + 1j * sin_x
    energy = np.sqrt(z*z+abs(w)**2)
    norm = np.sqrt(2*energy*(energy+abs(z)))
    a = np.where(z>=0, -w, energy-z)/norm
    b = np.where(z>=0, energy+z, -w.conj())/norm
    spinor = np.stack((a,b), axis=1)
    columns = (phase[None,:,None,:]*spinor[:,None,:,:]).reshape(len(ky),2*width,-1)
    factor = np.concatenate((columns[:,:,[0,-1]].real,
                             np.sqrt(2)*columns[:,:,1:-1].real,
                             np.sqrt(2)*columns[:,:,1:-1].imag),axis=-1)
    return np.ascontiguousarray(factor/np.sqrt(nx))


def spectrum(mass, width, nx, ny, twist):
    """Return small occupation amplitudes and boundary probe weights in both sectors."""
    k = 2*np.pi*(np.arange(ny)+twist)/ny
    sigma = np.empty((ny,width))
    wp, wh = np.empty_like(sigma), np.empty_like(sigma)
    for i in range(0,ny,32):
        sl = slice(i,i+32)
        factor = real_occupied_factor(k[sl],width,nx,mass)
        decompositions = [dgesdd(matrix,full_matrices=False) for matrix in factor]
        for j, (left, singular, _, info) in enumerate(decompositions):
            if info or not np.all(np.isfinite(singular)) or not np.all(np.isfinite(left)):
                decompositions[j] = dgesvd(factor[j],full_matrices=False)
                if decompositions[j][-1] or not np.all(np.isfinite(decompositions[j][0])) or not np.all(np.isfinite(decompositions[j][1])):
                    raise ArithmeticError("Both real occupied-factor SVD drivers failed")
        vectors = np.stack([item[0] for item in decompositions])
        values = np.stack([item[1] for item in decompositions])
        # Reflection of x and sigma_x take the occupied fiber into its complement.
        # The high-occupation partner thus has local weight of orbital 2 at W-1.
        sigma[sl] = values[:,-width:]
        wp[sl] = vectors[:,0,-width:]**2
        wh[sl] = vectors[:,-1,-width:]**2
    return sigma, wp, wh


def kernels(sigma, wp, wh, s, twist):
    """Positive signed Fourier convention and doubled quarter weights.

    Narrow singular values use a deliberately pessimistic backward-error scale.
    The returned phase budget varies the phases on the fixed computed spectrum;
    it does not certify the true covariance or its spectral projectors.
    """
    p = sigma**2
    h = 1-p
    valid = sigma>0
    e = np.zeros_like(p)
    e[valid] = np.log1p(-p[valid])-2*np.log(sigma[valid])
    phase = np.exp(1j*s*e)
    f = np.sqrt(sigma)*h**.75
    g = sigma**1.5*h**.25
    x = 2*np.sum(wp*f*phase + wh*g*phase.conj(),axis=1)
    z = 2*np.sum(wp*g*phase + wh*f*phase.conj(),axis=1)
    ordinary = np.sum(wp*phase+wh*phase.conj(),axis=1)
    # Unweighted phases within a degenerate almost-full or almost-empty
    # cluster can be inaccurate even for an excellent weighted kernel.
    ny, width = sigma.shape
    ds = 16*np.finfo(float).eps*np.sqrt(2*width)
    lower = np.maximum(sigma-ds,0.)
    with np.errstate(divide="ignore",invalid="ignore",over="ignore"):
        phase_error = np.where(lower>0,np.minimum(2.,2*abs(s)*ds/(lower*(1-(sigma+ds)**2))),2.)
    if s==0:
        phase_error.fill(0.)
    ex = 2*np.sum((wp*f+wh*g)*phase_error)/ny
    ez = 2*np.sum((wp*g+wh*f)*phase_error)/ny
    eu = np.sum((wp+wh)*phase_error)/ny
    signed = np.rint(np.fft.fftfreq(ny)*ny).astype(int)
    correction = np.exp(2j*np.pi*twist*signed/ny)
    outputs = np.fft.ifft(np.stack((x,z,ordinary)),axis=1)*correction
    return outputs[0], outputs[1], outputs[2], ex, ez, eu


def moments(sigma,wp,wh):
    p = sigma**2
    h = 1-p
    ny = len(sigma)
    a = 1-2*(wp*p+wh*h).sum()/ny
    c = 2*((wp+wh)*sigma*np.sqrt(h)).sum()/ny
    return float(a),float(c)
