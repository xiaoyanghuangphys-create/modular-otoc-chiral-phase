"""Finite-cylinder CMI enclosures from tails of the full resolvent in exact arithmetic.

Evaluations are floating-point diagnostics. Direct positive summation over the
exterior avoids subtracting small CMI from two order-one entropy increments.
"""
import os
for key in ("OPENBLAS_NUM_THREADS","VECLIB_MAXIMUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[key]='1'
import argparse
import csv
import sys
from pathlib import Path
import numpy as np
from scipy.linalg import svd
HERE=Path(__file__).resolve().parents[1];sys.path.insert(0,str(HERE/'src'))
from cmi_resolvent import symbol


def factors(pk,w,band,driver='gesdd'):
    """Return physical compression eigenvalues and vectors for a projector band.

    At each tangential momentum, the 2W by Lx factor consists of normalized
    restricted Fourier spinors. Empty and occupied factors are constructed
    independently, avoiding the subtraction of an occupation from one.
    """
    lx,ly=pk.shape[:2]; xs=np.arange(w)
    if not 1<=w<=lx:
        raise ValueError('Strip width must fit inside the transverse parent.')
    # If more than half the parent is retained, each restricted band factor
    # is tall and its remaining left singular vectors are exact null modes.
    full_basis=2*w>lx
    _,bands=np.linalg.eigh(pk)
    spin=bands[...,band]
    phase=np.exp(2j*np.pi*np.outer(xs,np.arange(lx))/lx)/np.sqrt(lx)
    levels=[];modes=[]
    for k in range(ly):
        fac=(phase[:,None,:]*spin[:,k].T[None,:,:]).reshape(2*w,lx)
        try:
            v,s,_=svd(fac,full_matrices=full_basis,check_finite=False,lapack_driver=driver)
        except np.linalg.LinAlgError:
            v,s,_=svd(fac,full_matrices=full_basis,check_finite=False,lapack_driver='gesvd')
        probabilities=np.pad(s*s,(0,2*w-len(s)))
        levels.append(probabilities);modes.append(v)
    return np.array(levels),np.array(modes)


def bounds(pk,w,radii,order=8,driver='gesdd',low=-51.,step=3.):
    """Integrate the rank-two Galerkin lower and upper estimates.

    Real-space axes after the inverse FFT are (y, x, orbital). The two source
    columns are both orbitals of (0,0). Positive Gram matrices sum all
    exterior targets at once for each requested graph radius.
    """
    ly=pk.shape[1];rank=2
    x,wt=np.polynomial.legendre.leggauss(order)
    edges=np.arange(low,.1*step,step)
    logt=(edges[:-1,None]+step/2*(x+1)).ravel()
    t=np.r_[np.exp(logt),2/(x+1)]
    ws=np.r_[np.tile(step/2*wt,len(edges)-1)*np.exp(logt),2*wt/(x+1)**2]
    # Two signs and rank-two core. This majorizes the integrated universal cap.
    low_omission=2*rank*np.exp(low)*(1-low+np.exp(low))
    # The radius is measured on a strip with open x and periodic y.
    dist=np.arange(w)[None,:]+np.minimum(np.arange(ly),ly-np.arange(ly))[:,None]
    cut=[np.broadcast_to((dist>r)[:,:,None],(ly,w,2)).reshape(-1) for r in radii]
    lbs=np.zeros((len(radii),len(t)));ubs=lbs.copy()
    for band in (0,1):
        eig,v=factors(pk,w,band,driver)
        for lo in range(0,len(t),8):
            ts=t[lo:lo+8]
            coeff=ts[None,None,:]/(ts[None,None,:]+eig[:,:,None])
            z=(coeff[:,:,:,None]*v[:,:2,:].conj().transpose(0,2,1)[:,:,None,:]).reshape(ly,2*w,-1)
            f=np.fft.ifft(v@z,axis=0).reshape(ly*2*w,len(ts),2).transpose(1,0,2)
            # The first two target rows give t M_R on the core.
            inv=np.linalg.inv(f[:,:2])
            for ir,mask in enumerate(cut):
                ff=f[:,mask,:]
                gram=ff.conj().transpose(0,2,1)@ff
                val=np.trace(inv@gram,axis1=1,axis2=2).real
                lbs[ir,lo:lo+len(ts)]+=val
                # H = M_R^(-1/2) (M_R - M_S) M_R^(-1/2).
                # val <= tr H <= trace_up, and D = -log det(I-H).
                trace_up=((1+ts)/ts)*val
                upper=np.minimum(rank*np.log1p(1/ts),((1+ts)/ts)**2*np.trace(gram,axis1=1,axis2=2).real)
                ok=trace_up<1
                upper[ok]=np.minimum(upper[ok],-np.log1p(-trace_up[ok]))
                ubs[ir,lo:lo+len(ts)]+=upper
    return lbs@ws,ubs@ws+low_omission


def main(out,masses,widths):
    out.mkdir(parents=True,exist_ok=True)
    for m in masses:
        p=symbol(192,240,m)
        for w in widths:
            dest=out/f'm{m:+g}_W{w}.csv'
            if dest.exists():continue
            radii=[4,8,12,16,20,24,30,36,40,48,64,80]
            a,b=bounds(p,w,radii,8)
            c,d=bounds(p,w,radii,12)
            with dest.open('w',newline='') as f:
                writer=csv.writer(f);writer.writerow(['m','Lx','Ly','W','ell','lower','upper','lower_order8','upper_order8'])
                writer.writerows(zip([m]*len(a),[192]*len(a),[240]*len(a),[w]*len(a),radii,c,d,a,b))
            print('bracket',m,w,flush=True)

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',type=Path,default=HERE/'data/cmi_brackets')
    parser.add_argument('--masses',type=float,nargs='+',default=[-1.5,-1.,-.5,2.5,3.])
    parser.add_argument('--widths',type=int,nargs='+',default=[4,16,64])
    args=parser.parse_args();main(args.out,args.masses,args.widths)
