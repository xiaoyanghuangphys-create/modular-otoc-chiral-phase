"""One-cut boundary spectral calculus on an infinite normal half-line.

The finite matrix is a truncation of the exponentially localized cross-cut
Hankel operator. It does not impose a second physical entanglement cut.
"""
from dataclasses import dataclass
import numpy as np


def projector_coefficients(k, mass, nx):
    """Return P[x] in the real orbital gauge diag(1,i), with e^(+i kx x)."""
    x = 2*np.pi*np.arange(nx)/nx
    b = np.sin(k)[:,None]
    z = mass + np.cos(k)[:,None] + np.cos(x)
    energy = np.sqrt(np.sin(x)**2 + b*b + z*z)
    t = np.fft.ifft(1/energy,axis=1).real
    sine = np.fft.ifft(np.sin(x)/energy,axis=1).imag
    dz = np.fft.ifft(z/energy,axis=1).real
    p = np.empty((len(k),nx,2,2))
    p[:,:,0,0] = -.5*dz
    p[:,:,1,1] = .5*dz
    p[:,0,0,0] += .5
    p[:,0,1,1] += .5
    p[:,:,0,1] = .5*(sine-b*t)
    p[:,:,1,0] = -.5*(sine+b*t)
    return p


@dataclass
class SpectralMeasure:
    eta: np.ndarray
    weight: np.ndarray
    signed_weight: np.ndarray
    mean_spin: np.ndarray
    hankel_leak: np.ndarray


def measures(k, mass, length, nx, chunk=64):
    """Joint boundary moments <E_H> and <E_H (1-2C)> for each mode."""
    if nx < 4*length:
        raise ValueError("Require nx >= 4*length to keep all required Fourier lags.")
    k = np.asarray(k)
    parts = [[] for _ in range(5)]
    indices = np.arange(length)
    folded_spin = np.array([[0.,-1.],[1.,0.]])
    for start in range(0,len(k),chunk):
        pk = projector_coefficients(k[start:start+chunk],mass,nx)
        block = pk[:,indices[:,None]+indices+1] @ folded_spin
        hankel = block.transpose(0,1,3,2,4).reshape(len(pk),2*length,2*length)
        E,V = np.linalg.eigh(hankel)
        su = -2*pk[:,:length,:,0].reshape(len(pk),2*length)
        su[:,0] += 1
        first = V[:,0,:]
        eta = abs(E)
        if np.max(eta)>.500000000002:
            raise ArithmeticError("Cross-cut norm exceeds its physical bound")
        # Separate diagnostic of the Hankel truncation, using the next L rows/columns.
        # Each omitted block with distance d has at most d copies in a Hankel matrix.
        # This finite Fourier sum is a diagnostic, not a continuum tail certificate.
        lag = np.arange(length+1,nx//2)
        multiplicity = lag - np.maximum(0,2*length-lag)
        leak = np.sqrt(np.einsum("d,kdij,kdij->k",multiplicity,pk[:,lag],pk[:,lag]))
        values = (np.minimum(.5,eta),first**2,first*np.einsum("kij,ki->kj",V,su),su[:,0],leak)
        for dest,val in zip(parts,values):
            dest.append(val)
    return SpectralMeasure(*(np.concatenate(vals) for vals in parts))


def kernels(spec, s, cutoff=1e-14):
    """Return doubled quarter symbols, onsite spin mean and doubled KMS moment."""
    eta = spec.eta
    active = eta>cutoff
    t = np.sqrt(np.maximum(0.,(1-2*eta)*(1+2*eta)))
    p = 2*eta**2/(1+t)
    hole = (1+t)/2
    energy = np.log(hole)-np.log(np.where(active,p,1))
    phase = np.exp(1j*s*energy)
    base = 2*np.sqrt(eta)
    low, high = base*np.sqrt(hole), base*np.sqrt(p)
    def combine(left,right,half_slope):
        left, right = left*phase, right*phase.conj()
        even = .5*(left+right)
        odd = np.divide(.5*(left-right),t,out=np.full_like(left,half_slope+2j*s),where=t>1e-9)
        return np.sum(np.where(active,even*spec.weight+odd*spec.signed_weight,0),axis=1)
    x, z = combine(low,high,.5), combine(high,low,-.5)
    return x,z,spec.mean_spin.mean(),2*np.mean(np.sum(eta*spec.weight,axis=1))


def at_positions(symbol, twist, positions):
    ys = np.asarray(positions,dtype=int)
    n = len(symbol)
    return np.fft.ifft(symbol)[ys%n]*np.exp(2j*np.pi*twist*ys/n)
