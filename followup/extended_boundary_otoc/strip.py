"""Extended boundary bilinears evolved by the modular Hamiltonian of the full strip."""
import argparse
import csv
from pathlib import Path
import sys

import numpy as np
from scipy.special import expit

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/"half_plane_otoc"/"src"))
from strip_rays import real_occupied_factor
from wick import four_point, kinetic_probe


def edge_modes(p, mass, width, nx, reflect=False, edge=0):
    """Low-occupation eigenvectors and their exact particle-hole partners at one edge."""
    logit = np.empty((len(p),2*width))
    columns = np.empty((len(p),2,2*width))
    for lo in range(0,len(p),64):
        sl = slice(lo,lo+64)
        ky = -p[sl] if reflect else p[sl]
        factors = real_occupied_factor(ky,width,nx,mass)
        u,s,_ = np.linalg.svd(factors,full_matrices=False)
        low = u[:,:,width:].reshape(len(ky),width,2,width)
        small = s[:,width:]
        # In the real orbital basis the unitary R_x sigma_x is proportional
        # to transverse reflection followed by the real antisymmetric 2x2 matrix.
        partner = low[:,width-1-edge,::-1,:].copy()
        partner[:,1,:] *= -1
        columns[sl] = np.concatenate((low[:,edge],partner),axis=2)
        with np.errstate(divide="ignore"):
            en = np.log1p(-small**2)-2*np.log(small)
        if not np.isfinite(en).all():
            raise ValueError("Use a twisted tangential grid to avoid an exact occupied-band endpoint")
        logit[sl] = np.concatenate((en,-en),axis=1)
        check=columns[sl] @ columns[sl].transpose(0,2,1)
        if np.max(abs(check-np.eye(2)))>1e-8:
            raise ArithmeticError("Edge spectral weights failed completeness")
        # Independent sum rule in the same gauge.
        actual=factors[:,2*edge:2*edge+2,:]
        reconstructed=(columns[sl]*expit(-logit[sl])[:,None,:]) @ columns[sl].transpose(0,2,1)
        if np.max(abs(reconstructed-actual@actual.transpose(0,2,1)))>2e-10:
            raise ArithmeticError("Edge covariance failed reconstruction")
    return logit,columns


def crossing(mass,width,nx,reflect=False):
    # At m=-1 two dispersion branches meet at zero. Resolve opposite slopes
    # by the weight on the probed left row at the positive and negative offsets.
    offsets=np.array([-.0002,-.0001,.0001,.0002])
    energies,col=edge_modes(offsets,mass,width,nx,reflect)
    values,weights=[],[]
    for h,u in zip(energies,col):
        pair=np.argsort(abs(h))[:2]
        weight=np.sum(u[:,pair]**2,axis=0)
        idx=pair[np.argmax(weight)]
        values.append(h[idx]);weights.append(max(weight))
    return (values[2]-values[1])/.0002,(values[3]-values[0])/.0004,min(weights)


def project(cols,w):
    return np.einsum("qim,qm,qjm->qij",cols,w,cols,optimize=False)


def as_section(lags,dy,twist):
    ny=len(lags)
    return (lags[dy]*np.exp(2j*np.pi*twist*dy/ny)[:,:,None,None]).transpose(0,2,1,3).reshape(2*len(dy),-1)


def cyclic_lines(aa,a1,a3):
    ls={}
    for i in range(4):
        for j in range(4):
            if i==j:continue
            d=(j-i)%4
            z=aa if d==2 else (a1 if d==1 else a3)
            if d!=2 and i%2: z=z.conj().T
            ls[i,j]=-z if i<j else z
    return ls


def study(mass,width,nx,ny,twist,reflect,profiles,ks,forms,ray_factors,out):
    if width < 1 or ny < 4 or nx < 2*width:
        raise ValueError("Insufficient strip or momentum dimensions")
    if any(r <= 0 or min(lengths)<3 for r,lengths in profiles) or min(ks)<1:
        raise ValueError("Use positive ensemble powers, k>=1 and ell>=3")
    out.parent.mkdir(parents=True,exist_ok=True)
    momentum=2*np.pi*(np.arange(ny)+twist)/ny
    energies,col=edge_modes(momentum,mass,width,nx,reflect)
    speed,vc,wt=crossing(-1.,width,nx,reflect)
    # For a band-insulating control use the same prescribed times as for m=-1.
    rows=[]
    for r,lengths in profiles:
        lp=-np.logaddexp(0,r*energies)
        lh=-np.logaddexp(0,-r*energies)
        one=np.exp(.25*lp+.75*lh)
        three=np.exp(.75*lp+.25*lh)
        half=np.fft.ifft(project(col,np.exp(.5*(lp+lh))),axis=0)
        ordinary=np.fft.ifft(project(col,np.exp(lp)),axis=0)
        for ell in lengths:
            d=np.arange(ell)[:,None]-np.arange(ell)
            if (max(ks)+3)*ell>=ny//2: raise ValueError("Increase tangential grid")
            aa=as_section(half,d,twist)
            occ_local=as_section(ordinary,d,twist)
            probes=[]
            for form in forms:
                b=kinetic_probe(ell,form)
                mean=np.einsum("ij,ji->",b,occ_local).real
                # Purely imaginary antisymmetric one-particle hopping has +/- paired spectrum.
                radius=np.sum(abs(np.linalg.eigvalsh(b)))/2+abs(mean)
                probes.append((form,b,radius))
            for k in ks:
                D=(k+1)*ell
                for label,t in ray_factors:
                    s=t if label=="fixed" else -t*D/speed
                    phase=np.exp(-1j*s*energies)
                    a1=as_section(np.fft.ifft(project(col,one*phase),axis=0),d-D,twist)
                    a3=as_section(np.fft.ifft(project(col,three*phase),axis=0),d-D,twist)
                    lines=cyclic_lines(aa,a1,a3)
                    for form,b,radius in probes:
                        z=four_point(b,b,lines)
                        imag=max(abs(v.imag) for v in z.values())
                        if imag>2e-7*max(1,abs(z["background"])):
                            raise ArithmeticError("Quarter contour failed reality check")
                        q=z["q_a"].real
                        bg=z["background"].real
                        cumulant=z["cumulant"].real/bg
                        lam=r*abs(speed)
                        rows.append(dict(mass=mass,width=width,reflect=int(reflect),ell=ell,k=k,
                            r=r,form=form,ray=label,s=s,reference_velocity=speed,velocity_check=vc,
                            reference_edge_weight=wt,lambda_reference=lam,nx=nx,ny=ny,twist=twist,
                            q=q,opnorm=radius,cumulant_over_Q2=cumulant,
                            exchange_over_Q2=z["exchange"].real/bg,
                            G_over_Q2=z["connected"].real/bg,
                            full_over_Q2=z["total"].real/bg,
                            G_opnorm=z["connected"].real/radius**4,
                            scaled_cumulant=ell*cumulant/lam,imag_residual=imag))
            print(f"m={mass:g} W={width} r={r:g} ell={ell} rows={len(rows)}",flush=True)
    with out.open("w",newline="") as fp:
        writer=csv.DictWriter(fp,fieldnames=list(rows[0]),lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--mass",type=float,default=-1.)
    ap.add_argument("--width",type=int,default=2)
    ap.add_argument("--nx",type=int,default=64)
    ap.add_argument("--ny",type=int,default=4096)
    ap.add_argument("--twist",type=float,default=.281)
    ap.add_argument("--reflect",action="store_true")
    ap.add_argument("--lengths",type=int,nargs="+",default=[8,16,32,64])
    ap.add_argument("--powers",type=float,nargs="+",default=[1.])
    ap.add_argument("--ks",type=int,nargs="+",default=[1])
    ap.add_argument("--forms",nargs="+",choices=["nearest","matched"],default=["nearest","matched"])
    ap.add_argument("--rays",nargs="+",default=["aligned","opposite","static","fixed"])
    ap.add_argument("--sweep",action="store_true",help="Sweep 41 signed time ratios from -2.5 to 2.5")
    ap.add_argument("--out",type=Path,required=True)
    args=ap.parse_args()
    rays={"aligned":1.,"opposite":-1.,"static":0.,"fixed":1.,"early":.75,"late":1.25}
    rates=[(name,rays[name]) for name in args.rays]
    if args.sweep:
        rates=[(f"ratio_{t:g}",t) for t in np.linspace(-2.5,2.5,41)]
    study(args.mass,args.width,args.nx,args.ny,args.twist,args.reflect,
          [(r,args.lengths) for r in args.powers],args.ks,args.forms,rates,args.out)


if __name__=="__main__":
    main()
