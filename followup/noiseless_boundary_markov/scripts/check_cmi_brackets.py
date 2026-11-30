"""Independently vary SVD driver, lower endpoint, node density and finite parent."""
import csv
from cmi_brackets import HERE,bounds,symbol

def run():
    out=HERE/'data/cmi_bracket_checks.csv'
    radii=[20,30,40,48,56,64,80]
    with out.open('w',newline='') as stream:
        writer=csv.writer(stream);writer.writerow(['m','W','Lx','Ly','order','driver','logt_min','step','ell','lower','upper'])
        for m in [-1.5,-1.,-.5,2.5,3.]:
            for lx,ly,driver,low,step in [(192,240,'gesvd',-48.,1.5),(256,336,'gesdd',-48.,1.5)]:
                params=[m,64,lx,ly,14,driver,low,step]
                lo,hi=bounds(symbol(lx,ly,m),64,radii,14,driver,low,step)
                writer.writerows([params+[r,a,b] for r,a,b in zip(radii,lo,hi)])
                stream.flush();print(*params,flush=True)
if __name__=='__main__':run()
