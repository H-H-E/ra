"""Secondary magnetic-only prediction using field traces from the fixed probe footprint.

Reports slopes without fitting to probe measurements. The field-only readout omits time
gating, wave diffraction, density and mode conversion. It is an exploratory comparator.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
import time

import numpy as np

from readout import add_packet
from simulation import BOUNDS, axis_values, fieldline, magnetic, read, spacing
from suite import DESIGNS, ARMS, HISTORIES, label


def footprint(a,shape):
    b=magnetic(a); twin=[v.copy() for v in a]
    add_packet(twin,shape,BOUNDS,.001)
    w=np.sum((magnetic(twin)-b)**2,axis=(0,1))
    x,y,_=axis_values(shape);X,Y=np.meshgrid(x,y)
    valid=w>w.max()*1e-7
    return np.c_[X[valid],Y[valid]],w[valid]/w[valid].sum()


def audit(root,d,arm,u,v,rev):
    path=root/d/label(arm,u,v,rev)
    out=path/"rays.json"
    if out.exists():return
    shape=DESIGNS[d][0];dx=spacing(shape)[0]
    ans={}
    for stage,name in (("post","frame999.bin"),("pre","frame013.bin")):
        a=read(path/name,shape)
        points,w=footprint(a,shape)
        p=fieldline(a,shape,points,4.13,4.65,step=.015)
        in_aperture=(abs(p[:,0]-.20)<.75)&(abs(p[:,1]-2.15)<.85)
        ans[stage+"_centroid_x"]=float(w@p[:,0])
        ans[stage+"_split"]=float(w@(in_aperture*np.clip(2*(p[:,0]-.20)/dx,-1,1)))
    out.write_text(json.dumps(ans)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("root",type=Path);p.add_argument("--jobs",type=int,default=1)
    args=p.parse_args()
    tasks=[(args.root,d,a,*h) for d in DESIGNS for a in ARMS for h in HISTORIES]
    while True:
        missing=[k for k in tasks if not (k[0]/k[1]/label(*k[2:])/"rays.json").exists()]
        if not missing:break
        ready=[k for k in missing if (k[0]/k[1]/label(*k[2:])/"metrics.json").exists()]
        with ThreadPoolExecutor(args.jobs) as pool:list(pool.map(lambda k:audit(*k),ready))
        if not ready:time.sleep(5)
