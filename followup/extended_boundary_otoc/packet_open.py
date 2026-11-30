"""Two finite-support crossing packets on the actual open ABC density matrix."""
import argparse
import csv
from pathlib import Path
import numpy as np
from open_abc import HERE,occupied_factors,cov_spectrum,supports
from chiral_modular.models import projector_k,real_kernel
from wick import insertion_blocks,four_point,centered_norm


def packets(ell):
    mid=(np.arange(ell)+.5)/ell
    even=np.sin(np.pi*mid)**2
    even/=np.linalg.norm(even)
    odd=np.sin(2*np.pi*mid)
    odd-=even*(even@odd)
    odd/=np.linalg.norm(odd)
    basis=np.column_stack((even,odd))
    # U† (sin p) U on the two supported spatial orbitals.
    overlap=basis[1:].T @ basis[:-1]
    b=.5j*(overlap-overlap.T)
    val=np.linalg.eigvalsh(b)[-1]
    spinor=np.array([1.,1j])/np.sqrt(2)
    return np.kron(basis,spinor[:,None]), b/val, val


def run(ells,nx,ny,path):
    width=2; k=1
    pk=projector_k(nx,ny,-1.)
    kernels=real_kernel(pk); f=occupied_factors(pk,width)
    with path.open("w",newline="") as stream:
        wr=None
        for ell in ells:
            p,holes,h,v=cov_spectrum(kernels,f,width,(2+k)*ell)
            a,c=supports(ell,width,k)
            source,b,val=packets(ell)
            ua=v[a].conj().T@source; uc=v[c].conj().T@source
            mean=(p@np.einsum("ij,ij->i",ua@b,ua.conj())).real
            siga=ua.conj().T@(p[:,None]*ua)
            for t in (-1.5,-1.,-.5,0.,.5,1.,1.5):
                s=t*(k+1)*ell/2
                rr=four_point(b,b,insertion_blocks(p,holes,np.exp(1j*s*h)[:,None]*ua,uc))
                fd=rr["background"].real
                row=dict(ell=ell,k=k,W=width,m=-1.0,nx=nx,ny=ny,s=s,ray=t,
                         compression_eigenvalue=val,mean=mean,norm=centered_norm(b,mean),
                         packet_occupation_min=np.linalg.eigvalsh(siga)[0],
                         packet_occupation_max=np.linalg.eigvalsh(siga)[-1],
                         q_a=rr["q_a"].real,q_c=rr["q_c"].real,
                         G=rr["connected"].real/fd,K4=rr["cumulant"].real/fd,
                         exchange=rr["exchange"].real/fd,imag=rr["total"].imag/fd)
                if wr is None:
                    wr=csv.DictWriter(stream,fieldnames=list(row),lineterminator="\n");wr.writeheader()
                wr.writerow(row)
            stream.flush();print("completed",ell,flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--ell",nargs="+",type=int,default=[16,32,64,128])
    p.add_argument("--nx",type=int,default=80);p.add_argument("--ny",type=int,default=1280)
    p.add_argument("--out",type=Path,default=HERE/"data/open_packet.csv")
    args=p.parse_args()
    if max(args.ell)*6>=args.ny: p.error("increase longitudinal circumference")
    run(args.ell,args.nx,args.ny,args.out)
