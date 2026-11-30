"""Boundary spectral measure of the semi-infinite isotropic QWZ cylinder.

The half-line has a simple boost ladder. Its two overlaps with the full-line
Bloch-band boost states give the left-edge weight and the two probabilities.
See direct.md for the joint spectral decomposition and the phase convention.
"""
import numpy as np
from scipy import fft
from scipy.linalg import eigh_tridiagonal


def primitive(f):
    """Integral from 0 to x on a uniform periodic grid, including the zero mode."""
    n = f.shape[-1]
    modes = fft.fftfreq(n, 1/n)
    modes[0] = 1
    transformed = fft.fft(f)
    transformed[..., 0] = 0
    zero_mean = fft.ifft(transformed/(1j*modes)).real
    x = 2*np.pi*np.arange(n)/n
    return f.mean(axis=-1, keepdims=True)*x + zero_mean - zero_mean[..., :1]


def ladder(k, mass, radius, nx):
    """Return boost values and moduli of normalized lower/upper-band overlaps."""
    k = np.asarray(k, dtype=float).reshape(-1, 1)
    a, b = mass+np.cos(k), np.sin(k)
    x = 2*np.pi*np.arange(nx)/nx
    off = a + np.exp(-1j*x)
    energy = np.sqrt(abs(off)**2 + b*b)
    inverse = 1/energy
    spacing = 1/inverse.mean(axis=-1,keepdims=True)
    theta = spacing*primitive(inverse)

    # A single nonsingular periodic spinor gauge per transverse circle.
    top = b >= 0
    denom = 2*energy*(energy+abs(b))
    norm = np.sqrt(denom)
    v1 = np.where(top, (energy+b)/norm, off/norm)
    v2 = np.where(top, off.conj()/norm, (energy-b)/norm)
    berry_density = np.where(top,1,-1)*(1+a*np.cos(x))/denom
    shift = 0.5-berry_density.mean(axis=-1,keepdims=True)
    berry = primitive(berry_density)
    vplus = (v1+v2)/np.sqrt(2)
    vminus = (v1.conj()-v2.conj())/np.sqrt(2)
    prefactor = np.sqrt(spacing/energy)
    baseplus = vplus*prefactor*np.exp(1j*(x/2-berry-shift*theta))
    baseminus = vminus*prefactor*np.exp(1j*(x/2+berry+shift*theta))

    j = np.arange(-radius,radius+1)
    plus = np.empty((len(k),len(j)))
    minus = np.empty_like(plus)
    power = np.exp(-1j*radius*theta)
    step = np.exp(1j*theta)
    for col in range(len(j)):
        plus[:,col] = abs(np.mean(baseplus*power.conj(),axis=-1))
        minus[:,col] = abs(np.mean(baseminus*power,axis=-1))
        power *= step
    return spacing*(j+shift), minus, plus


def projected_jacobi(k,mass,depth,nx,cut):
    """Independent check using padded boost eigenvectors and positive band norms."""
    a, b = mass+np.cos(k), np.sin(k)
    pos = np.arange(depth)+.5
    diag = np.column_stack((b*pos,-b*pos)).ravel()
    hop = np.empty(2*depth-1)
    hop[::2]=a*pos
    hop[1::2]=np.arange(1,depth)
    boost, vectors = eigh_tridiagonal(diag,hop,select='v',select_range=(-cut,cut),check_finite=False)
    weight = (vectors[0]+vectors[1])**2/2
    u = fft.fft(vectors[::2],n=nx,axis=0)/np.sqrt(nx)
    v = fft.fft(vectors[1::2],n=nx,axis=0)/np.sqrt(nx)
    off = (a+np.exp(-2j*np.pi*np.arange(nx)/nx))[:,None]
    energy = np.sqrt(abs(off)**2+b*b)
    hu, hv = (b*u+off*v)/energy, (off.conj()*u-b*v)/energy
    particle = np.sum(abs(u-hu)**2+abs(v-hv)**2,axis=0)/4
    hole = np.sum(abs(u+hu)**2+abs(v+hv)**2,axis=0)/4
    return boost,weight,particle,hole,depth*abs(vectors[-1])


def kernel_error(p,h,amplitude_error,pa,ha,s):
    """Perturbation radius for a summed amplitude given bounds on input moduli.

    p,h here are moduli of Bloch overlaps, not occupation probabilities.
    The quarter weights times local spectral mass have powers (1/2,3/2)
    and (3/2,1/2). Modular phases use 2(log h - log p).
    """
    d = amplitude_error
    with np.errstate(divide="ignore",invalid="ignore"):
        lp = np.where(p>d,-np.log1p(-d/p),np.inf)
        lh = np.where(h>d,-np.log1p(-d/h),np.inf)
    factor = np.hypot(pa,2*s)*lp+np.hypot(ha,2*s)*lh
    return ((p+d)**pa*(h+d)**ha*np.minimum(2.,factor)).sum(axis=-1)


def halfline_rays(mass,ny,nx,radius,twist,times,rays,amplitude_error=2e-14):
    k=2*np.pi*(np.arange(ny)+twist)/ny
    bands=2*radius+1
    pm=np.empty((ny,bands))
    hm=np.empty_like(pm)
    for start in range(0,ny,128):
        sl=slice(start,min(start+128,ny))
        _,pm[sl],hm[sl]=ladder(k[sl],mass,radius,nx)
    weights=pm**2+hm**2
    # Positive completeness identity; cap negative roundoff at zero for an upper estimate.
    lost=np.maximum(0.,1-weights.sum(axis=1))+2*amplitude_error*(pm+hm+amplitude_error).sum(axis=1)+8*np.finfo(float).eps
    missing=lost.mean()
    a=1-2*np.sum(pm*pm)/ny
    c=2*np.sum(pm*hm)/ny
    da=2*(missing+np.sum((2*pm+amplitude_error)*amplitude_error)/ny)
    dc=2*(missing+np.sum((pm+hm+amplitude_error)*amplitude_error)/ny)
    q1=2*np.sqrt(pm)*hm**1.5
    q3=2*pm**1.5*np.sqrt(hm)
    with np.errstate(divide='ignore',invalid='ignore'):
        energy=2*(np.log(hm)-np.log(pm))
    energy=np.where(np.isfinite(energy),energy,0.)  # A zero overlap has vanishing regulated weight.
    output=[]
    for s in times:
        phase=np.exp(1j*s*energy)
        xy,zv,ordy=fft.ifft(np.stack([(phase*q1).sum(axis=1),(phase*q3).sum(axis=1),
                                       (phase*weights).sum(axis=1)]),axis=1)
        if s==0:
            static=(xy,zv)
        dx=2*(kernel_error(pm,hm,amplitude_error,.5,1.5,s).mean()+missing)
        dz=2*(kernel_error(pm,hm,amplitude_error,1.5,.5,s).mean()+missing)
        if s:
            # |U-Utilde| for the full sum of two monomials of moduli and phases.
            with np.errstate(divide='ignore',invalid='ignore'):
                lp=np.where(pm>amplitude_error,-np.log1p(-amplitude_error/pm),np.inf)
                lh=np.where(hm>amplitude_error,-np.log1p(-amplitude_error/hm),np.inf)
            du=missing+np.sum((2*(pm+hm)+2*amplitude_error)*amplitude_error
                               +(weights+2*(pm+hm+amplitude_error)*amplitude_error)*
                               np.minimum(2,2*s*(lp+lh)))/ny
        else:du=missing+da
        for v in rays:
            y=int(np.floor(v*s)) if s else int(v)
            if abs(y)>ny//4:continue
            i=y%ny
            twist_phase=np.exp(2j*np.pi*twist*y/ny)
            x,z,u=xy[i]*twist_phase,zv[i]*twist_phase,ordy[i]*twist_phase
            g,g2,g4=connected(x,z,a,c)
            gs=connected(static[0][i]*twist_phase,static[1][i]*twist_phase,a,c)[0]
            bound=contour_budget(x,z,a,c,dx,dz,da,dc)
            output.append(dict(m=mass,Nky=ny,Nkx=nx,J=radius,twist=twist,s=s,y=y,v=v if s else '',
                               G=g,G2=g2,G4=g4,G0=gs,delta=g-gs,X_re=x.real,X_im=x.imag,Z_re=z.real,Z_im=z.imag,
                               U_re=u.real,U_im=u.imag,a=a,c=c,dx=dx,dz=dz,du=du,G_spectral_allowance=bound,
                               mean_missing_weight=missing,overlap_error=amplitude_error))
    return output


def connected(x,z,a,c):
    g2=4*(a*a-c*c)*(np.conj(x)*z).real-4*a*c*(abs(x)**2-abs(z)**2)
    g4=abs(x*x+z*z)**2
    return g2+g4,g2,g4


def contour_budget(x,z,a,c,dx,dz,da,dc):
    xx,zz=abs(x),abs(z)
    dm=xx*dz+zz*dx+dx*dz
    dnorm=(2*xx+dx)*dx+(2*zz+dz)*dz
    dcoef=(2*abs(a)+da)*da+(2*abs(c)+dc)*dc
    dac=abs(a)*dc+abs(c)*da+da*dc
    return (4*(abs(a*a-c*c)*dm+dcoef*(xx+dx)*(zz+dz))+
            4*(abs(a*c)*dnorm+dac*((xx+dx)**2+(zz+dz)**2))+
            (2*abs(x*x+z*z)+dnorm)*dnorm)
