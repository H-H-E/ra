"""Secondary checks of the write, the probe footprint, and no-write sensitivity."""
import argparse
import json
from pathlib import Path

import numpy as np

from readout import add_packet, score
from simulation import (PILOT, axis_values, fieldline, magnetic, read, run,
                        source_seeds, wrapped_y)
from suite import DESIGNS, HISTORIES, label


def injected_footprint(a,shape):
    # Cell weights are the initial perturbation energy summed through the packet.
    # Trace from the central source plane for an approximate footprint registration.
    b=magnetic(a)
    perturbed=[v.copy() for v in a]
    from simulation import BOUNDS
    add_packet(perturbed,shape,BOUNDS,.001)
    weights=np.sum((magnetic(perturbed)-b)**2,axis=(0,1))
    x,y,_=axis_values(shape)
    X,Y=np.meshgrid(x,y)
    allowed=weights>weights.max()*1e-7
    points=np.c_[X[allowed],Y[allowed]]
    weights=weights[allowed]
    top=fieldline(a,shape,points,z0=4.13,z1=6.)
    bottom=fieldline(a,shape,points,z0=4.13,z1=0.)
    in_patch=(abs(top[:,0]-.25)<.28)&(abs(wrapped_y(top[:,1]-2.8))<.55)
    in_core=(abs(bottom[:,0]-.37)<=.14)&(abs(wrapped_y(bottom[:,1]))<=.14)
    from simulation import wrapped_y
    radius2=np.minimum((bottom[:,0]-.225)**2,(bottom[:,0]-.525)**2)+wrapped_y(bottom[:,1])**2
    return {"sampled_energy_on_any_write_support":float(np.average(radius2<.59**2,weights=weights)),
            "sampled_energy_on_C":float(np.average(in_patch,weights=weights)),
            "sampled_energy_on_writer_core":float(np.average(in_core,weights=weights))}


def writer(root,design):
    shape,_,_=DESIGNS[design]
    points=source_seeds()
    terms=[]
    for u,v,rev in HISTORIES:
        a=read(root/design/label('sham',u,v,rev)/'frame013.bin',shape)
        landing=fieldline(a,shape,points,z1=1.)
        terms.append((1-2*rev)*u*v*(landing-points)/4)
    contrast=np.sum(terms,axis=0)
    return {"rms_signed_displacement":float(np.sqrt(np.mean(np.sum(contrast**2,axis=1)))),
            "midpoint_xy":contrast[len(points)//2].tolist()}


def controls(root):
    data={}
    for d in ("base","fine"):
        shape,width,peak=DESIGNS[d]
        for arm in ("sham","switch","off"):
            loc=root/("cal-"+d+"-"+arm)
            if not (loc/"frame999.bin").exists():
                run(loc,shape,amplitude=0.,spacing=.25,sheet_width=width,
                    eta_peak=0. if arm=="sham" else peak,patch_y=-1.65 if arm=="off" else 1.35)
            a=read(loc/"frame999.bin",shape)
            checks={"nominal":{}, "half":{"strength":.0005},"short_buffer":{"cut":3.30}}
            if arm=="sham": checks.update({"negative_tilt":{"tilt":-.15},"positive_tilt":{"tilt":.15}})
            value={k:score(a,shape,root,**kwargs) for k,kwargs in checks.items()}
            value["final_footprint"]=injected_footprint(a,shape)
            value["pre_footprint"]=injected_footprint(read(loc/"frame013.bin",shape),shape)
            data[d+"-"+arm]=value
            (root/"calibration.json").write_text(json.dumps(data,indent=2)+"\n")
    return data


if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("root",type=Path);p.add_argument("mode",choices=["controls","writer"])
    args=p.parse_args()
    if args.mode=="controls": controls(args.root)
    else:
        data={d:writer(args.root,d) for d in DESIGNS}
        (args.root/"donor.json").write_text(json.dumps(data,indent=2)+"\n")
