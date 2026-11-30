"""Multiprecision half-line contact spectra from continuum transverse Fourier moments."""
import argparse
import csv
from pathlib import Path

import mpmath as mp

ROOT=Path(__file__).resolve().parents[1]


def blocks(k,mass,length):
    a=mp.mpf(mass)+mp.cos(k)
    b=mp.sin(k)
    A=1+a*a+b*b
    S=(A+mp.sqrt(A*A-4*a*a))/2
    r=a/S
    coeff=[(-r)**d*mp.binomial(2*d,d)/4**d/mp.sqrt(S)*
           mp.hyp2f1(mp.mpf(".5"),d+mp.mpf(".5"),d+1,r*r) for d in range(2*length+1)]
    all_p={}
    for d in range(2*length):
        left,right=coeff[abs(d-1)],coeff[d+1]
        dz=a*coeff[d]+(left+right)/2
        si=(left-right)/2
        all_p[d]=mp.matrix([[((d==0)-dz)/2,(si-b*coeff[d])/2],
                             [(-si-b*coeff[d])/2,((d==0)+dz)/2]])
    return all_p


def spectrum(k,mass,length):
    p=blocks(k,mass,length)
    n=2*length
    # Right cross-folding matrices are multiplied only by the real 2x2 skew rotation.
    H=mp.matrix(n,n)
    T=mp.matrix(n,n)
    for i in range(n):
        for j in range(n):
            x,y=i//2,j//2
            u,v=i%2,j%2
            H[i,j]=p[x+y+1][u,1-v]*(1-2*v)
            T[i,j]=(i==j)-2*(p[x-y][u,v] if x>=y else p[y-x][v,u])
    val,vec=mp.eigsy(H)
    out=[]
    for j in range(n):
        eta=abs(val[j])
        if eta<mp.mpf("1e-65"):continue
        v=vec[:,j]
        charge=mp.fdot(v,T*v)
        small=2*eta**2/(1+mp.sqrt(max(mp.mpf(0),1-4*eta**2)))
        family="edge" if eta>mp.mpf(".3") else ("particle" if charge>0 else "hole")
        out.append((family,eta,small,v[0]**2,abs(charge**2+4*eta**2-1)))
    return sorted(out,key=lambda row:-row[1])


def run(out):
    rows=[]
    for length,dps in [(8,82),(12,109)]:
        with mp.workdps(dps):
            for mass in ("-1","-.5"):
                for k0 in ([mp.mpf(0)] if mass=="-1" else [-mp.pi/3,mp.pi/3]):
                    for qtext in ("1e-2","1e-3","1e-4"):
                        q=mp.mpf(qtext)
                        ranks={}
                        for family,eta,p,w,err in spectrum(k0+q,mass,length):
                            ranks[family]=ranks.get(family,0)+1
                            if ranks[family]>3:continue
                            rows.append([mass,mp.nstr(k0,28),qtext,length,dps,family,ranks[family],
                                         *[mp.nstr(v,30) for v in [eta,p,w,err]]])
    with out.open("w",newline="") as stream:
        writer=csv.writer(stream)
        writer.writerow(["m","contact","q","L","digits","family","rank","eta","small_probability",
                         "orb1_weight","charge_consistency"])
        writer.writerows(rows)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out",type=Path,default=ROOT/"data/contact_modes.csv")
    run(parser.parse_args().out)
