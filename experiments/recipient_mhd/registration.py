"""Diagnose mixed flux and choose a better-registered probe using no-write states only."""
import argparse
from itertools import product
import json
from pathlib import Path

import numpy as np

from simulation import axis_values, fieldline, read, spacing, wrapped_y
from suite import DESIGNS


def mapping(root,design,points=None):
    shape=DESIGNS[design][0]
    folder=root/('cal-'+design+'-switch')
    early=read(folder/'frame013.bin',shape);late=read(folder/'frame999.bin',shape)
    x,y,_=axis_values(shape);X,Y=np.meshgrid(x,y)
    p=np.c_[X.ravel(),Y.ravel()] if points is None else points
    before=fieldline(early,shape,p,4.13,0.)
    after=fieldline(late,shape,p,4.13,0.)
    top0=fieldline(early,shape,p,4.13,6.)
    top1=fieldline(late,shape,p,4.13,6.)
    at_detector=fieldline(late,shape,p,4.13,4.65)
    def at_c(q):return (abs(q[:,0]-.25)<.28)&(abs(wrapped_y(q[:,1]-2.8))<.55)
    radius2=np.minimum((before[:,0]-.225)**2,(before[:,0]-.525)**2)+wrapped_y(before[:,1])**2
    former_write=radius2<.59**2
    core=(abs(after[:,0]-.37)<=.14)&(abs(wrapped_y(after[:,1]))<=.14)
    return {"new_only":core&~former_write&at_c(top0)&at_c(top1), "early":former_write,
            "core":core,"early_c":at_c(top0),"late_c":at_c(top1),"detect":at_detector}


def weights(shape,xc,yc,wx,wy):
    nx,ny,_=shape
    x=np.linspace(-2,2,nx+1);y=np.linspace(-3,3,ny+1)
    r=((x[None,:]-xc)/wx)**2+((y[:,None]-yc)/wy)**2
    az=np.maximum(1-r,0)**3
    dx,dy,_=spacing(shape)
    bx=np.diff(az,axis=0)/dy;by=-np.diff(az,axis=1)/dx
    w=((bx[:,1:]+bx[:,:-1])/2)**2+((by[1:]+by[:-1])/2)**2
    return w.ravel()/w.sum()


def select(root):
    maps={d:mapping(root,d) for d in ('base','fine')}
    def evaluate(cfg):
        stats={}
        for d,m in maps.items():
            w=weights(DESIGNS[d][0],*cfg)
            stats[d]={k:float(w@v) for k,v in m.items() if k!='detect'}
            stats[d]['detector']=(w@m['detect']).tolist()
        return stats
    best=-1;selection=None
    for cfg in product(np.arange(.05,.56,.05),np.arange(1.0,2.91,.1),(.34,.44),(.34,.44,.54)):
        stats=evaluate(cfg)
        if max(s['early'] for s in stats.values())>.05:continue
        gain=min(s['new_only'] for s in stats.values())
        if gain>best:best=gain;selection={'configuration':list(cfg),'stats':stats}
    return {'primary':evaluate((.20,1.93,.48,.48)), 'best':selection,'minimum_for_replay':.20,
            'eligible':bool(best>=.20)}


def subcell_primary(root,design):
    shape=DESIGNS[design][0]
    x,y,_=axis_values(shape);X,Y=np.meshgrid(x,y)
    points=np.c_[X.ravel(),Y.ravel()]
    w=weights(shape,.20,1.93,.48,.48)
    active=w>1e-8*w.max()
    points,w=points[active],w[active]
    dx,dy,_=spacing(shape)
    output={}
    for n in (1,3,5,9):
        offset=(np.arange(n)+.5)/n-.5
        du,dv=np.meshgrid(offset*dx,offset*dy)
        rays=(points[:,None,:]+np.c_[du.ravel(),dv.ravel()][None,:,:]).reshape(-1,2)
        density=np.repeat(w/(w.sum()*n*n),n*n)
        labels=mapping(root,design,rays)
        output[n]={k:float(density@v) for k,v in labels.items() if k!="detect"}
    return output


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('root',type=Path);args=p.parse_args()
    data=select(args.root)
    data["within_cell_sampling"]={d:subcell_primary(args.root,d) for d in ("base","fine")}
    (args.root/'registration.json').write_text(json.dumps(data,indent=2)+'\n')
    print(json.dumps(data,indent=2))
