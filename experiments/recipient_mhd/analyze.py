"""Compute paired readouts and physical gates, retaining one JSON row per assignment."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import time

import numpy as np

from readout import score
from simulation import axis_values, fieldline, magnetic, read, source_seeds, spacing, wrapped_y
from suite import ARMS, DESIGNS, HISTORIES, label


def connectivity(arrays, shape, step):
    seeds=source_seeds()
    ends=fieldline(arrays,shape,seeds,step=step)
    included=(abs(ends[:,0]-.25)<.28)&(abs(wrapped_y(ends[:,1]-2.8))<.55)
    # Normal flux at the writer, bilinear interpolation of CT face Bz.
    from scipy.ndimage import map_coordinates
    dx,dy,_=spacing(shape)
    weights=map_coordinates(arrays[3][0],[(seeds[:,1]+3)/dy-.5,(seeds[:,0]+2)/dx-.5],order=1)
    return float(included.mean()),float(np.average(included,weights=weights))


def analyze(root,design,arm,u,v,rev):
    shape,_,_=DESIGNS[design]
    folder=root/design/label(arm,u,v,rev)
    out=folder/"metrics.json"
    if out.exists():return
    early=read(folder/"frame013.bin",shape)
    late=read(folder/"frame999.bin",shape)
    pre,_=connectivity(early,shape,.04); post,flux=connectivity(late,shape,.04)
    refined,_=connectivity(late,shape,.02)
    dx,dy,dz=spacing(shape)
    div=np.diff(late[1],axis=2)/dx+np.diff(late[2],axis=1)/dy+np.diff(late[3],axis=0)/dz
    x,y,z=axis_values(shape)
    roi=(abs(x[None,None,:]-.20)<.4)&(abs(y[None,:,None]-2.15)<.55)&(abs(z[:,None,None]-4.4)<.55)
    prev=None; variations=[]
    for t in range(56,61):
        b=magnetic(read(folder/f"frame{t:03}.bin",shape))[:,roi]
        if prev is not None:variations.append(float(np.sum((b-prev)**2)/np.sum(b*b)))
        prev=b
    t,work,heat,kin=np.loadtxt(folder/"budget.tsv").T
    quiet=kin[t>=14]
    work_time=t<3.0
    data={"design":design,"arm":arm,"u":u,"v":v,"reverse":rev,
          "pre_seed_fraction":pre,"post_seed_fraction":post,"post_flux_fraction":flux,
          "trace_step_change":abs(post-refined),"max_div_b":float(abs(div).max()),
          "quiet_kinetic_max":float(quiet.max()),"quiet_field_change_max":max(variations),
          "wall_work":float(np.trapezoid(work[work_time],t[work_time])),
          "ohmic_heat":float(np.trapezoid(heat,t)),
          "isolated":score(late,shape,root), "before_switch":score(early,shape,root)}
    temp=out.with_suffix(".tmp")
    temp.write_text(json.dumps(data,indent=2)+"\n")
    temp.replace(out)


def main():
    p=argparse.ArgumentParser();p.add_argument("root",type=Path);p.add_argument("designs",nargs="+",choices=DESIGNS)
    p.add_argument("--jobs",type=int,default=3);p.add_argument("--wait",action="store_true")
    args=p.parse_args()
    tasks=[(args.root,d,a,*h) for d in args.designs for a in ARMS for h in HISTORIES]
    while True:
        remaining=[k for k in tasks if not (k[0]/k[1]/label(*k[2:])/"metrics.json").exists()]
        if not remaining:break
        ready=[k for k in remaining if (k[0]/k[1]/label(*k[2:])/"frame999.bin").exists()
               and (k[0]/k[1]/label(*k[2:])/"log").read_text().find("Terminating on time limit")>=0]
        with ThreadPoolExecutor(args.jobs) as pool:
            list(pool.map(lambda k:analyze(*k),ready))
        if not args.wait:break
        if not ready:time.sleep(5)


if __name__=="__main__": main()
