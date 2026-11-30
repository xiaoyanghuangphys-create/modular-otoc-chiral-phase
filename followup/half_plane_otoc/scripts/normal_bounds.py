"""Analytic normal-direction truncation and transverse trapezoid norm bounds.

Entries are floating-point evaluations. The analytic inequalities and
the exact rational upper bounds for r in the report specify the bounds.
"""
import csv
from math import comb, sqrt
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]


def bound(mass,length,nx):
    # max |r(ky)| occurs at a tangential reflection-invariant momentum.
    r=2/3 if mass==-.5 else .5
    d0=1+abs(mass)
    c=comb(2*length,length)/4**length
    Z=(1+d0*r+r*r)/sqrt(2*(1-r*r))
    trunc=Z*c*r**length*sqrt((length+1)/(1-r*r)+r*r/(1-r*r)**2)
    # For each block lag <=2L-1, bound both groups of Nx-spaced Fourier aliases.
    alias=2*length*Z*r**(nx-2*length)/(1-r**nx)
    return trunc,alias


if __name__=="__main__":
    with (ROOT/"data/normal_bounds.csv").open("w",newline="") as f:
        writer=csv.writer(f)
        writer.writerow(["m","length","Nx","truncation_norm_bound","transverse_alias_norm_bound"])
        for mass in (-1.5,-1.,-.5):
            for length,nx in ((12,128),(14,128),(18,160),(20,160),(20,192),(32,256),(40,384)):
                writer.writerow([mass,length,nx,*bound(mass,length,nx)])
