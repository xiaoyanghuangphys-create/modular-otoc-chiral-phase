"""Evaluate the analytic lower bound on the bulk CMI per row in log space."""
import csv
from pathlib import Path
import numpy as np
from scipy.special import gammaln, logsumexp


def log_curvature_bound(mass, max_buffer, panels=256):
    """Log bounds for singleton CMI densities d(0), ..., d(max_buffer).

    Each momentum panel uses the smallest guaranteed magnitude of one
    covariance coefficient. See theory.md. The formula is a lower bound
    in exact arithmetic; the evaluation here uses binary64.
    """
    if panels < 3 or max_buffer < 0:
        raise ValueError("Use at least three panels and a nonnegative buffer")
    x = np.linspace(0, np.pi, panels + 1)
    sine = np.sin(x)
    sine[[0,-1]] = 0
    c = np.cos(x)
    a = mass + c
    # C = 1 + sin(x)^2 + a^2 = 2 + m^2 + 2 m cos(x).
    energy_term = 2 + mass**2 + 2*mass*c
    cmax = np.maximum(energy_term[:-1], energy_term[1:])
    amin = np.where(a[:-1]*a[1:] > 0, np.minimum(abs(a[:-1]),abs(a[1:])),0)
    dmax = (cmax + np.sqrt(np.maximum(cmax**2 - 4*amin**2,0)))/2
    smin = np.minimum(sine[:-1], sine[1:])
    keep = (amin > 0) & (smin > 0)
    logrho = np.log(amin[keep]/dmax[keep])
    logscale = np.log(smin[keep]/(2*np.sqrt(dmax[keep])))
    r = np.arange(1,max_buffer+2,dtype=float)
    # binom(2r,r)/4^r = Gamma(r+1/2)/(sqrt(pi)*Gamma(r+1)).
    logbinom = gammaln(r+.5)-gammaln(r+1)-.5*np.log(np.pi)
    log_l = logbinom[:,None] + r[:,None]*logrho + logscale
    panel_values = 3*log_l - np.logaddexp(0, np.log(2)+log_l)
    return logsumexp(panel_values,axis=1)-np.log(panels)


def growing_bound(logd, ell, k):
    b = k*ell
    weights = np.convolve(np.ones(ell,dtype=int),np.ones(ell,dtype=int))
    return logsumexp(np.log(weights)+logd[b:b+len(weights)])


def main():
    lengths = (1,2,4,6,8,12,16,24,32,48,64,96,128,192,256)
    output = Path(__file__).with_name("data") / "lower_bound.csv"
    output.parent.mkdir(exist_ok=True)
    with output.open("w",newline="") as stream:
        w = csv.writer(stream,lineterminator="\n")
        w.writerow(["mass","ell","k","panels","log10_density_lower_bound"])
        for m in (-1.5,-1.,-.5):
            logd = log_curvature_bound(m,6*max(lengths)-2)
            for ell in lengths:
                for k in (1,2,4):
                    w.writerow([m,ell,k,256,growing_bound(logd,ell,k)/np.log(10)])


if __name__=="__main__":
    main()
