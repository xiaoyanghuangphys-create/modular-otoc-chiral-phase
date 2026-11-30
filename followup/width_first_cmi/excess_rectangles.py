"""Wide rectangle entropies from one real particle-hole sector of flattened H times inversion."""
import argparse
import csv
import math
from pathlib import Path
import sys

import numpy as np
from scipy.linalg import eigvalsh
from scipy.special import xlogy

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "src"))
from chiral_modular.models import projector_k, real_kernel


def signed_kernel(nx, ny, mass):
    flat = -2 * projector_k(nx, ny, mass)
    flat[..., 0, 0] += 1
    flat[..., 1, 1] += 1
    return real_kernel(flat)


def real_block(kernel, width, length):
    """Restrict QD to +1 eigenspace of R_x sigma_x and impose R_x K reality."""
    # Site i=(x,y) labels the ket (|x,y,up>+|W-1-x,y,down>)/sqrt(2).
    # D=R_x R_y sigma_z; Q=1-2C. Form only the Wn by Wn real block.
    size = width * length
    real = np.empty((size,size), dtype=float, order="F")
    x_rep = np.minimum(np.arange(width),width-1-np.arange(width))
    # New basis vectors are even and i times odd about the transverse center.
    phase = np.where(np.arange(width)<=width-1-np.arange(width),1.,1j)
    signs = np.where(phase==1.,1.,-1.)
    middle = x_rep==width-1-x_rep
    scale = np.where(middle,.5,1/np.sqrt(2.))
    yy = np.arange(length)[:,None] + np.arange(length)[None,:] - (length-1)
    def entries(x,z):
        return kernel[x+z-width+1,yy,0,0] - kernel[x-z,yy,0,1]
    # The reflected partner at both arguments complex-conjugates the full block.
    for a,x in enumerate(x_rep):
        for b in range(a+1):
            z=x_rep[b]
            block=(entries(x,z)+signs[b]*entries(x,width-1-z))
            combined=block+signs[a]*signs[b]*block.conj()
            combined*=phase[a].conjugate()*phase[b]*scale[a]*scale[b]
            if np.max(np.abs(combined.imag))>3e-14:
                raise ArithmeticError("Reflection-reality check failed")
            sl=slice(a*length,(a+1)*length); sr=slice(b*length,(b+1)*length)
            real[sl,sr]=combined.real
            if a!=b: real[sr,sl]=combined.real.T
    return real


def entropy(kernel, width, n):
    real=real_block(kernel,width,n)
    vals=eigvalsh(real,lower=True,overwrite_a=True,driver="evd",check_finite=False)
    raw=(1-np.abs(vals))/2
    if raw.min() < -1e-10: raise ArithmeticError("Unphysical signed spectrum")
    nu=np.maximum(raw,0)
    s=2*math.fsum(-xlogy(nu,nu) - xlogy(1-nu,1-nu))
    return dict(S=s,min_occ=raw.min(),clipped=int(np.count_nonzero(raw<0)))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mass",type=float,required=True)
    parser.add_argument("--w",type=int,nargs="+",required=True)
    parser.add_argument("--ell",type=int,nargs="+",required=True)
    parser.add_argument("--k",type=int,nargs="+",default=[1,2])
    parser.add_argument("--cap",type=int,default=4608)
    parser.add_argument("--nx",type=int,default=384)
    parser.add_argument("--ny",type=int,default=512)
    parser.add_argument("--tag",default="wide")
    args=parser.parse_args()
    if max(args.w)>=args.nx//2: parser.error("Increase normal grid")
    kernel=signed_kernel(args.nx,args.ny,args.mass)
    path=HERE/"data"/f"excess_{args.tag}_m{args.mass:g}.csv"
    with path.open("w",newline="") as handle:
        writer=csv.DictWriter(handle,fieldnames=["m","W","n","Nx","Ny","S","min_occ","clipped"],lineterminator="\n")
        writer.writeheader()
        for w in args.w:
            cases=[(ell,k) for ell in args.ell for k in args.k if w*(k+2)*ell<=args.cap]
            sizes=sorted({i*ell for ell,k in cases for i in range(k,k+3)})
            if sizes and max(sizes)>=args.ny//2: parser.error("Increase longitudinal grid")
            for n in sizes:
                row=entropy(kernel,w,n)
                writer.writerow(dict(m=args.mass,W=w,n=n,Nx=args.nx,Ny=args.ny,**row))
                handle.flush()


if __name__=="__main__":
    main()
