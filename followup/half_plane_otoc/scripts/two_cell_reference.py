"""All-band finite width-two velocity estimate for the regular reference."""
import csv
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import minimize_scalar
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"src"))
from hankel import projector_coefficients


def energy(k,nx):
    p=projector_coefficients(np.atleast_1d(k),-1.5,nx)
    sites=np.arange(2)
    blocks=p[:,(sites[:,None]-sites)%nx]
    val=np.linalg.eigvalsh(blocks.transpose(0,1,3,2,4).reshape(-1,4,4))
    return np.log1p(-val)-np.log(val)


def measure(nx,h):
    grid=np.linspace(.00015,np.pi-.00015,2049)
    def speed(k):return (energy(k-h,nx)-energy(k+h,nx))/(2*h)
    sample=speed(grid)
    rows=[]
    for j in range(4):
        i=np.argmax(abs(sample[:,j]))
        opt=minimize_scalar(lambda k:-abs(speed(k)[0,j]),bounds=(grid[max(0,i-1)],grid[min(i+1,len(grid)-1)]),method="bounded")
        k=max([grid[i],opt.x],key=lambda k:abs(speed(k)[0,j]))
        rows.append([-1.5,2,nx,h,j,k,speed(k)[0,j]])
    return rows


if __name__=="__main__":
    with (ROOT/"data/two_cell_speeds.csv").open("w",newline="") as stream:
        writer=csv.writer(stream)
        writer.writerow(["m","W","Nx","derivative_step","occupation_rank","k","signed_velocity"])
        for nx,h in [(80,1e-4),(160,3e-5)]:writer.writerows(measure(nx,h))
