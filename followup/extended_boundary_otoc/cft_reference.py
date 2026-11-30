"""Thermal chiral stress four-point Ward identity on the infinite spatial line.

Distances are in thermal lengths beta*v. All four operators are centered.
The filter is sin(pi*x/L)^2 on [0,L], their offsets alternate between 0
and delta, with ordered Euclidean contour times 0,1/4,1/2,3/4.
"""
import argparse
import csv
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.special import expit
from scipy.sparse import diags

HERE = Path(__file__).resolve().parent


def contour(length, displacement, mesh, radius, central_charge=1.):
    n = int(round(length*mesh))
    if n < 2 or radius <= 0 or central_charge <= 0:
        raise ValueError("Use positive length, radius and central charge")
    h = length/n
    x = (np.arange(n)+.5)*h
    profile = np.sin(np.pi*x/length)**2
    return ward_integrals(profile,profile,h,displacement,radius,central_charge)


def interval_contour(length, k, mesh, radius, tail):
    """Actual single-interval modular flow in a chiral CFT thermal state.

    Residual displacement is zero on the translation ray calibrated in
    physical coordinates. The uniformized profiles include the Jacobian.
    """
    total = (k+2)*length
    n = int(round((length+2*tail)*mesh))
    h = (length+2*tail)/n
    r = (np.arange(n)+.5)*h-tail
    left = 2*np.pi*r
    right = 2*np.pi*(r-total)
    x = (np.logaddexp(0,left)-np.logaddexp(0,right))/(2*np.pi)
    keep = (x>0)&(x<length)
    jacobian = expit(left[keep])-expit(right[keep])
    f = np.zeros(n)
    f[keep] = np.sin(np.pi*x[keep]/length)**2/jacobian
    # The reflection r -> length-r gives the right probe after center translation.
    return ward_integrals(f,f[::-1],h,0,radius,1.)


def direct_interval_check(length, k, order=180):
    """Independent Gauss-Legendre integral in physical x coordinates."""
    total = (k+2)*length
    nodes,weights = np.polynomial.legendre.leggauss(order)
    x = (1+nodes)*length/2
    u = np.log(np.sinh(np.pi*x)/np.sinh(np.pi*(total-x)))/(2*np.pi)
    du_dx = .5*(1/np.tanh(np.pi*x)+1/np.tanh(np.pi*(total-x)))
    roots = np.sqrt(weights*length/2)*np.sin(np.pi*x/length)*du_dx
    coordinates = (u+total-length,-u,u+total-length,-u)
    d,p = {},{}
    for i in range(4):
        for j in range(i+1,4):
            z = coordinates[i][:,None]-coordinates[j] + 1j*(i-j)/4
            mat = roots[:,None]*(np.pi/np.sinh(np.pi*z))**2*roots
            d[i,j], d[j,i] = mat,mat.T
            p[i,j] = .5*np.sum(mat*mat)
    norm = p[0,2]*p[1,3]
    pair = (p[0,1]*p[2,3]+p[0,3]*p[1,2])/norm
    cycle = sum(np.trace(d[0,i]@d[i,j]@d[j,k]@d[k,0])
                for i,j,k in ((1,2,3),(1,3,2),(2,1,3)))/norm
    return pair.real, cycle.real


def ward_integrals(f_a, f_c, h, displacement, radius, central_charge):
    n = len(f_a)
    root_weight = [diags(np.sqrt(h*f)) for f in (f_a,f_c)]
    offsets = (0, displacement, 0, displacement)
    kernels = {}
    pairs = {}
    for i in range(4):
        for j in range(i+1,4):
            shift = offsets[i]-offsets[j]
            low = max(1-n, int(np.ceil((shift-radius)/h)))
            high = min(n-1, int(np.floor((shift+radius)/h)))
            ds = np.arange(low, high+1)
            if ds.size == 0:
                raise ValueError("Integration cutoff misses the probes; increase radius")
            z = np.pi*(shift-ds*h + 1j*(i-j)/4)
            factors = np.pi**2/np.sinh(z)**2
            mat = diags(factors, offsets=ds, shape=(n,n), dtype=complex, format="csr")
            mat = (root_weight[i%2] @ mat @ root_weight[j%2]).tocsr()
            kernels[i,j] = mat
            kernels[j,i] = mat.T.tocsr()
            pairs[i,j] = .5*central_charge*mat.multiply(mat).sum()
    norm = pairs[0,2]*pairs[1,3]
    crossed = (pairs[0,1]*pairs[2,3]+pairs[0,3]*pairs[1,2])/norm
    loops = []
    for a,b,c,d in [(0,1,2,3),(0,1,3,2),(0,2,1,3)]:
        first = kernels[a,b] @ kernels[b,c]
        last = kernels[c,d] @ kernels[d,a]
        loops.append(first.multiply(last.T).sum())
    connected = central_charge*sum(loops)/norm
    if max(abs(z.imag) for z in (crossed,connected)) > 1e-8:
        raise ArithmeticError("Quarter contour is not real to numerical accuracy")
    return crossed.real, connected.real


def fermion_mixture(theta, cubic=0.):
    """Aligned stress plus charge, independent continuum occupation cumulants.

    Here beta=v=1. theta=beta*a is the charge admixture, cubic=a3/beta**2.
    The particle and hole have charges +1 and -1 at positive energy.
    """
    def densities(e, degree):
        n = expit(-e)
        var = n*(1-n)
        bernoulli_cumulant = var if degree == 2 else var*(1-6*var)
        energy_charge = e+cubic*e**3
        return ((energy_charge+theta)**degree+(energy_charge-theta)**degree)*bernoulli_cumulant/(2*np.pi)
    k2 = quad(densities,0,np.inf,args=(2,),epsabs=2e-13)[0]
    k4 = quad(densities,0,np.inf,args=(4,),epsabs=2e-13)[0]
    return k2,k4


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--lengths",nargs="+",type=float,default=(.5,1,2,4,8,16,32,64,128))
    p.add_argument("--out",type=Path,default=HERE/"data"/"cft_ward.csv")
    args = p.parse_args()
    args.out.parent.mkdir(parents=True,exist_ok=True)
    rows = []
    for l in args.lengths:
        for d in (0.,.5):
            runs = [contour(l,d*l,mesh,r) for mesh,r in ((16,4.5),(20,5.0))]
            crossed, connected = runs[-1]
            rows.append(dict(ell_over_thermal_length=l,displacement_over_ell=d,
                             wick_crossed=crossed,kappa4=connected,full_F=1+crossed+connected,
                             ell_kappa4=l*connected,
                             crossed_mesh_difference=abs(crossed-runs[0][0]),
                             kappa_mesh_difference=abs(connected-runs[0][1])))
    with args.out.open("w",newline="") as f:
        w = csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    with args.out.with_name("cft_interval.csv").open("w",newline="") as f:
        w = csv.writer(f,lineterminator="\n")
        w.writerow(["ell_over_thermal_length","k","wick_crossed","kappa4","ell_kappa4",
                    "full_F","crossed_mesh_difference","kappa_mesh_difference",
                    "physical_coordinate_crossed","physical_coordinate_ell_kappa4"])
        for l in args.lengths:
            base = interval_contour(l,1,16,4.5,4.5)
            crossed, connected = interval_contour(l,1,20,5.,5.)
            check = direct_interval_check(l,1) if l<=4 else None
            w.writerow([l,1,crossed,connected,l*connected,1+crossed+connected,
                        abs(crossed-base[0]),abs(connected-base[1]),
                        check[0] if check else "", l*check[1] if check else ""])
    # Ratio of fourth to squared second profile integrals for f=sin^2(pi*u).
    profile_ratio = 35/18
    with args.out.with_name("cft_mixture.csv").open("w",newline="") as f:
        w = csv.writer(f,lineterminator="\n")
        w.writerow(["beta_times_a","a3_over_beta_squared","kappa2_per_length","kappa4_per_length",
                    "ell_kappa4_over_lambda","apparent_c","true_c","analytic_apparent_c"])
        admixtures = [(a,0.) for a in (0.,.5,1.,2.,np.pi)]
        admixtures += [(0.,g) for g in (.001,.005,.01)]
        for theta,cubic in admixtures:
            k2,k4 = fermion_mixture(theta,cubic)
            amplitude = profile_ratio*k4/k2**2
            exact_charge = 1+3*(theta/np.pi)**2 if cubic == 0 else ""
            w.writerow([theta,cubic,k2,k4,amplitude,(140/np.pi)/amplitude,1.,exact_charge])


if __name__=="__main__":
    main()
