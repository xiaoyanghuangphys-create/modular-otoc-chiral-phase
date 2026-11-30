"""Matrix-valued spectral measures for whole-exterior one-site edge CMI."""
import numpy as np


def spectral_measure(matrix, indices):
    ev,q=np.linalg.eigh(matrix)
    v=q[indices,:].T
    return np.clip(ev,0.,1.), (v[:,:,None]*v[:,None,:].conj()).reshape(len(ev),-1)


def strip_measure(pk,width):
    kx_cov=np.fft.ifft(pk,axis=0)
    x=np.arange(width)
    blocks=kx_cov[(x[:,None]-x[None,:])%pk.shape[0]]
    vals=[]; weights=[]
    for k in range(pk.shape[1]):
        block=blocks[:,:,k].transpose(0,2,1,3).reshape(2*width,2*width)
        v,w=spectral_measure(block,[0,1])
        vals.append(v); weights.append(w/pk.shape[1])
    return np.concatenate(vals),np.vstack(weights)


def nodes(order):
    x,w=np.polynomial.legendre.leggauss(order)
    lo,hi=np.arange(-40.,0.,4.),np.arange(-36.,4.,4.)
    logt=(x[:,None]+1)/2*(hi-lo)[None,:]+lo
    small=np.exp(logt).ravel(); wsmall=(np.exp(logt)*w[:,None]*(hi-lo)[None,:]/2).ravel()
    y=(x+1)/2
    return small,wsmall,y,w/2


def integrated_cmi(full,local,order=12,return_parts=False):
    t,ws,y,wl=nodes(order)
    eye=np.eye(2)[None,:,:]
    result=[]
    for complement in (False,True):
        def pieces(measure):
            lam,wts=measure
            if complement:
                lam=1-lam
            # t (t+C)^-1 projected onto A, and the regular remainder in its
            # large-t expansion I-y C_A + y² <C²(1+y C)^-1>_A, y=1/t.
            small=((t[:,None]/(t[:,None]+lam))@wts).reshape(-1,2,2)
            second=((lam**2/(1+y[:,None]*lam))@wts).reshape(-1,2,2)
            first=(lam@wts).reshape(2,2)
            return small,second,first
        af,bf,_=pieces(full)
        al,bl,first=pieces(local)
        log_small=np.linalg.slogdet(af)[1]-np.linalg.slogdet(al)[1]
        local_large=eye-y[:,None,None]*first+y[:,None,None]**2*bl
        d=np.linalg.solve(local_large,bf-bl)
        # det(I+y² d)=1+y² tr(d)+y^4 det(d), jacobian dt=dy/y².
        trace=np.trace(d,axis1=1,axis2=2).real
        log_large=np.log1p(y**2*(trace+y**2*np.linalg.det(d).real))/y**2
        result.append(ws@log_small+wl@log_large)
    return result if return_parts else sum(result)
