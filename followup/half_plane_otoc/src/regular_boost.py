"""Multiprecision transverse rapidity integrals for the regular half-plane.

The cyclic sigma-y positive core has no eigenvector nodes in this regular
Jacobi problem. Physical-orbital zeros are restored algebraically after
interpolating the positive amplitudes in each smooth gauge patch.
"""
from functools import lru_cache

import mpmath as mp
import numpy as np
from scipy.fft import dct


@lru_cache(None)
def twiddles(n,digits):
    return [mp.exp(-2j*mp.pi*j/n) for j in range(n//2)]


def fourier(values, inverse=False):
    n=len(values)
    if n==1:return values
    ev=fourier(values[::2],inverse);od=fourier(values[1::2],inverse)
    tw=twiddles(n,mp.mp.dps)
    terms=[t.conjugate()*v for t,v in zip(tw,od)] if inverse else [t*v for t,v in zip(tw,od)]
    return [u+v for u,v in zip(ev,terms)]+[u-v for u,v in zip(ev,terms)]


def integral(values,x):
    n=len(values)
    freq=fourier(values)
    mean=mp.re(freq[0])/n
    freq[0]=freq[n//2]=0
    for j in range(1,n//2):
        freq[j]/=1j*j
        freq[n-j]/=-1j*j
    inv=fourier(freq,True)
    return mean,[mean*t+(mp.re(z)-mp.re(inv[0]))/n for t,z in zip(x,inv)]


@lru_cache(None)
def angles(nx,digits):
    x=[2*mp.pi*j/nx for j in range(nx)]
    return x,[mp.exp(-1j*v) for v in x]


def spectral_node(k,nx,radius):
    """High-precision energies, cyclic weights, boosts and completeness."""
    a=mp.mpf('-1.5')+mp.cos(k);b=mp.sin(k)
    x,ex=angles(nx,mp.mp.dps)
    o=[a+v for v in ex]
    e=[mp.sqrt(abs(v)**2+b*b) for v in o]
    mean,theta=integral([1/v for v in e],x)
    delta=1/mean
    theta=[delta*v for v in theta]
    denom=[2*v*(v+abs(b)) for v in e]
    B,br=integral([(1 if b>=0 else -1)*(1+a*v.real)/z for v,z in zip(ex,denom)],x)
    basep=[];basem=[];step=[]
    # By the real Fourier-coefficient symmetry, pairs +/- x contribute a real sum.
    for i in range(nx//2+1):
        norm=mp.sqrt(denom[i]);off=o[i]
        v1,v2=((e[i]+b)/norm,off.conjugate()/norm) if b>=0 else (off/norm,(e[i]-b)/norm)
        scale=mp.sqrt(delta/e[i])*(1 if i in (0,nx//2) else 2)/nx
        angle=br[i]+(mp.mpf('.5')-B)*theta[i]
        basep.append(v1*scale*mp.exp(1j*(x[i]/2-angle+radius*theta[i])))
        basem.append(-v2.conjugate()*scale*mp.exp(1j*(x[i]/2+angle-radius*theta[i])))
        step.append(mp.exp(1j*theta[i]))
    result=[]
    for j in range(-radius,radius+1):
        am=abs(mp.fsum(z.real for z in basem))
        ap=abs(mp.fsum(z.real for z in basep))
        xi=delta*(j+mp.mpf('.5')-B)
        result.append([float(2*mp.log(ap/am)),float(mp.log(am*am+ap*ap)),float(xi)])
        for i,s in enumerate(step):
            basep[i]*=s.conjugate()
            basem[i]*=s
    return np.asarray(result)


def panel_data(nx,degree,nper,radius,digits,progress=None):
    panels=[]
    with mp.workdps(digits):
        for i in range(2*nper):
            a=-mp.pi+mp.pi*i/nper
            b=-mp.pi+mp.pi*(i+1)/nper
            data=[]
            for n in range(degree):
                z=mp.cos(mp.pi*(n+mp.mpf('.5'))/degree)
                data.append(spectral_node((a+b)/2+z*(b-a)/2,nx,radius))
            coeff=dct(np.asarray(data),axis=0,type=2)/degree
            coeff[0]*=.5
            panels.append(coeff)
            if progress:progress(i)
    return np.asarray(panels)


def sampled(panels,k):
    n=len(panels)
    m=panels.shape[2]
    fields=np.empty((len(k),m,3))
    grid=np.linspace(-np.pi,np.pi,n+1)
    for i in range(n):
        select=(k>=grid[i]) & (k<grid[i+1])
        if not select.any():continue
        x=2*(k[select]-grid[i])/(grid[i+1]-grid[i])-1
        fields[select]=np.polynomial.chebyshev.chebval(x,panels[i]).transpose(2,0,1)
    en,logr,boost=(fields[:,:,j] for j in range(3))
    a=-1.5+np.cos(k);b=np.sin(k)
    core=(1+(2*boost-b[:,None])/a[:,None])**2/2*np.exp(logr)
    p=np.exp(-np.logaddexp(0,en));h=np.exp(-np.logaddexp(0,-en))
    return en,core,p,h
