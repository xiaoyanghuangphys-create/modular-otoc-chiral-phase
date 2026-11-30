"""Physical-temperature OTOC of two interval-supported wave packets on one row."""
import csv
from pathlib import Path

import numpy as np
from scipy.linalg import block_diag
from scipy.special import expit

from strip import crossing, cyclic_lines, edge_modes
from wick import four_point

HERE = Path(__file__).resolve().parent
LENGTHS = (8,16,32,64,128,256,512,1024,2048)
KS = (1,2,4)
STACKS = {
    "one": ((1,1.),),
    "reflected": ((-1,1.),),
    "two": ((1,1.),(1,1.)),
    "opposite pair": ((1,1.),(-1,1.)),
    "two plus one minus": ((1,1.),(1,1.),(-1,1.)),
    "unequal two": ((1,1.),(1,.5)),
    "hidden second": ((1,1.),(1,0.)),
    "hidden counterpropagating partner": ((1,1.),(-1,0.)),
}


def write(name, rows):
    with (HERE / "data" / name).open("w",newline="") as stream:
        writer = csv.DictWriter(stream,fieldnames=list(rows[0]),lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def packets(ell):
    u=(np.arange(ell)+.5)/ell
    first=np.sin(np.pi*u)**2
    first/=np.linalg.norm(first)
    second=np.sin(2*np.pi*u)
    second-=first*(first@second)
    second/=np.linalg.norm(second)
    orbitals=np.column_stack((first,second))
    # Compress the nearest-neighbor sin(p) hopping of the whole chain.
    shifted=orbitals[1:].T@orbitals[:-1]
    kernel=.5j*(shifted-shifted.T)
    positive=abs(kernel[0,1])
    return orbitals,kernel/positive,positive


def crossing_spinor():
    h,u=edge_modes(np.array([.0001]),-1.,2,96)
    pair=np.argsort(abs(h[0]))[:2]
    candidate=u[0][:,pair]
    spin=candidate[:,np.argmax(np.sum(candidate**2,axis=0))]
    spin*=np.sign(spin[0])
    spin/=np.linalg.norm(spin)
    if np.linalg.norm(spin-[1/np.sqrt(2),1/np.sqrt(2)])>1e-6:
        raise ArithmeticError("Unexpected spinor on the left crossing")
    return spin


def wave_pairs(ell,p,twist):
    orbitals,b,raw=packets(ell)
    ny=len(p)
    shifted=orbitals*np.exp(-2j*np.pi*twist*np.arange(ell)/ny)[:,None]
    wave=np.fft.fft(shifted,n=ny,axis=0)/np.sqrt(ny)
    pairs=wave.conj()[:,:,None]*wave[:,None,:]
    if np.linalg.norm(pairs.sum(axis=0)-np.eye(2)) > 1e-11:
        raise ArithmeticError("Fourier normalization failed")
    return b,raw,pairs


def contract(pairs,kernel):
    return np.einsum("pab,p->ab",pairs,kernel,optimize=False)


def evaluate(b,lines):
    z=four_point(b,b,lines)
    if max(abs(w.imag) for w in z.values())>1e-10*max(1.,abs(z["background"])):
        raise ArithmeticError("Nonreal regulated four point")
    return {j:float(z[j].real) for j in z}


def summary(z):
    bg=z["background"]
    return dict(Q=z["q_a"],K=z["cumulant"],P=z["exchange"],K_over_Q2=z["cumulant"]/bg,
                P_over_Q2=z["exchange"]/bg,G_over_Q2=z["connected"]/bg,
                F_over_Q2=z["total"]/bg)


def scan(mass,width,reflect,nx,ny,twist,lengths,spin,stack_input):
    p=2*np.pi*(np.arange(ny)+twist)/ny
    # Keep this calibration fixed across reflected, gapped and trivial controls.
    speed,check,_=crossing(-1.,2,nx)
    h,u=edge_modes(p,mass,width,nx,reflect)
    weights=np.einsum("a,pam->pm",spin,u)**2
    lp,lh=-np.logaddexp(0,h),-np.logaddexp(0,-h)
    half=(weights*np.exp(.5*(lp+lh))).sum(axis=1)
    occupied=(weights*expit(-h)).sum(axis=1)
    w1=weights*np.exp(.25*lp+.75*lh)
    w3=weights*np.exp(.75*lp+.25*lh)
    rows=[]
    for ell in lengths:
        b,raw,pairs=wave_pairs(ell,p,twist)
        aa=contract(pairs,half)
        cov=contract(pairs,occupied)
        mean=np.trace(b@cov).real
        # Centering dΓ(b) shifts its extreme many-body eigenvalues ±1.
        opnorm=1+abs(mean)
        for k in KS:
            D=(k+1)*ell
            if 2*(D+ell)>=ny:
                continue
            translated=np.exp(-1j*p*D)
            for ray in (1,-1,0):
                s=-ray*D/speed
                phase=np.exp(-1j*s*h)
                a1=contract(pairs,translated*(w1*phase).sum(axis=1))
                a3=contract(pairs,translated*(w3*phase).sum(axis=1))
                lines=cyclic_lines(aa,a1,a3)
                result=summary(evaluate(b,lines))
                if stack_input is not None and k==1 and ell in (64,128,256,512,1024,2048) and ray:
                    stack_input[(1-2*int(reflect),ell,ray)]=(b,lines)
                rows.append(dict(mass=mass,W=width,reflect=int(reflect),ell=ell,k=k,
                                 ray=ray,s=s,v=speed,v_check=check,nx=nx,ny=ny,twist=twist,
                                 kinetic_eigenvalue=raw,spin0=spin[0],spin1=spin[1],mean=mean,
                                 opnorm=opnorm,covariance_error=np.linalg.norm(cov-.5*np.eye(2),2),
                                 **result))
    return rows


def stack_rows(saved):
    rows=[]
    lengths=sorted({ell for sign,ell,ray in saved})
    for name,copies in STACKS.items():
        for ell in lengths:
            obs={}
            for ray in (1,-1):
                # Perform the centered four-point cycles on the full direct sum.
                # Cross-copy disconnected pair products are included automatically.
                bs=[weight*saved[sign,ell,ray][0] for sign,weight in copies]
                ls=[saved[sign,ell,ray][1] for sign,weight in copies]
                b=block_diag(*bs)
                blocks={ij:block_diag(*(line[ij] for line in ls)) for ij in ls[0]}
                obs[ray]=summary(evaluate(b,blocks))
            dp,dm=obs[1]["K_over_Q2"],obs[-1]["K_over_Q2"]
            total=dp+dm
            rows.append(dict(stack=name,ell=ell,k=1,target_chern=sum(c[0] for c in copies),
                             Q=obs[1]["Q"],forward=dp,backward=dm,
                             N_inferred=-1/total,N_plus_inferred=-dp/total**2,
                             N_minus_inferred=-dm/total**2,c_inferred=(dm-dp)/total**2))
    return rows


def main():
    spin=crossing_spinor()
    fine,coarse=[],[]
    stacks={}
    for nx,ny,twist,rows in ((48,16384,.271,coarse),(96,32768,.413,fine)):
        for m,w,refl in ((-1.,2,False),(-1.,2,True),(-1.,4,False),
                         (-1.5,2,False),(2.5,2,False)):
            values=scan(m,w,refl,nx,ny,twist,LENGTHS,spin,
                        stacks if rows is fine and m==-1 and w==2 else None)
            rows.extend(values)
        write("packet_fine.csv" if rows is fine else "packet_coarse.csv",rows)
    write("packet_stacks.csv",stack_rows(stacks))
    fields=("mass","W","reflect","ell","k","ray")
    by_key={tuple(row[k] for k in fields):row for row in coarse}
    comparisons=[]
    for row in fine:
        first=by_key.get(tuple(row[k] for k in fields))
        if first is None: continue
        comparisons.append(dict(**{k:row[k] for k in fields},
                             Q_change=row["Q"]-first["Q"],
                             K_normalized_change=row["K_over_Q2"]-first["K_over_Q2"],
                             P_normalized_change=row["P_over_Q2"]-first["P_over_Q2"]))
    # All aspect ratios of the longest interval fit on the next grid.
    # This separately checks the k=4 endpoint absent from the coarse scan.
    deep=[]
    for m,w,refl in ((-1.,2,False),(-1.,2,True),(-1.,4,False),
                     (-1.5,2,False),(2.5,2,False)):
        deep.extend(scan(m,w,refl,112,65536,.337,[2048],spin,None))
    write("packet_deep.csv",deep)
    by_key={tuple(row[k] for k in fields):row for row in fine}
    for row in comparisons:
        row["comparison"]="fine minus coarse"
    for row in deep:
        first=by_key[tuple(row[k] for k in fields)]
        comparisons.append(dict(**{k:row[k] for k in fields},
                             Q_change=row["Q"]-first["Q"],
                             K_normalized_change=row["K_over_Q2"]-first["K_over_Q2"],
                             P_normalized_change=row["P_over_Q2"]-first["P_over_Q2"],
                             comparison="deep minus fine"))
    write("packet_grid_check.csv",comparisons)


if __name__ == "__main__":
    main()
