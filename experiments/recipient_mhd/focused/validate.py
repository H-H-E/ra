"""Independently weigh the packet and audit the tag with directly sampled field lines."""
import argparse
import json
from pathlib import Path
import numpy as np

from maps import GRIDS, receiver
from search import DECIDING, family, row, score
from simulation import axis_values, fieldline, magnetic, read, source_seeds, wrapped_y


def packet_weights(shape,config,heights):
    nx,ny,_=shape
    xc,yc,r1,r2,angle=config
    dx,dy=4/nx,6/ny
    xx=np.linspace(-2,2,nx+1)[None,:]-xc
    yy=np.linspace(-3,3,ny+1)[:,None]
    weights=[]
    for z in heights:
        y=wrapped_y(yy-yc-.6*(z-4.13))
        u=(xx*np.cos(angle)+y*np.sin(angle))/r1
        v=(-xx*np.sin(angle)+y*np.cos(angle))/r2
        az=np.maximum(0,1-u*u-v*v)**3*max(0,1-((z-4.13)/.30)**2)**3
        bx=np.diff(az,axis=0)/dy
        by=-np.diff(az,axis=1)/dx
        weights.append(((bx[:,:-1]+bx[:,1:])/2)**2+((by[:-1]+by[1:])/2)**2)
    w=np.array(weights)
    return w/w.sum()


def original_and_new(a,b,shape,xy,z,step):
    pre=fieldline(a,shape,xy,z,0.,step)
    old=np.minimum((pre[:,0]-.225)**2,(pre[:,0]-.525)**2)+wrapped_y(pre[:,1])**2 < .59**2
    prior=fieldline(a,shape,xy,z,6.,step)
    new=np.zeros(len(xy),dtype=bool)
    candidate=np.flatnonzero(~old & receiver(prior))
    if len(candidate):
        bottom=fieldline(b,shape,xy[candidate],z,0.,step)
        core=(abs(bottom[:,0]-.37)<=.14)&(abs(wrapped_y(bottom[:,1]))<=.14)
        selected=candidate[core]
        if len(selected):
            new[selected]=receiver(fieldline(b,shape,xy[selected],z,6.,step))
    return old,new


def audit(root,grid,config,n_draw):
    shape=GRIDS[grid];nx,ny,_=shape
    a=read(root/grid/"frame013.bin",shape);b=read(root/grid/"frame999.bin",shape)
    data=np.load(root/f"{grid}-q9-step0.04.npz")
    maps=data["maps"][1:];z=data["heights"][1:]
    w=packet_weights(shape,config,z)
    manual=np.array([np.sum(maps[:,i]*w) for i in (0,1)]+[w.max()])
    expected=score(maps,z,config[None,:])[0]
    np.testing.assert_allclose(manual,expected,atol=1e-13,rtol=0)
    rng=np.random.default_rng(93061)
    iz,iy,ix=np.unravel_index(rng.choice(w.size,size=n_draw,p=w.ravel()),w.shape)
    x,y,_=axis_values(shape)
    xy=np.column_stack((x[ix]+rng.uniform(-.5,.5,n_draw)*4/nx,
                        y[iy]+rng.uniform(-.5,.5,n_draw)*6/ny))
    old=np.zeros(n_draw,bool);new=np.zeros(n_draw,bool)
    for layer in np.unique(iz):
        i=iz==layer
        old[i],new[i]=original_and_new(a,b,shape,xy[i],z[layer],.02)
    ends=[fieldline(state,shape,source_seeds(),0.,6.,.02) for state in (a,b)]
    return {"independent_discrete_energy":row(manual),"monte_carlo_draws":n_draw,
            "monte_carlo_strict_count":int(new.sum()),"monte_carlo_old_count":int(old.sum()),
            "monte_carlo_strict_overlap":float(new.mean()),"monte_carlo_old_overlap":float(old.mean()),
            "writer_seeds_in_receiver_before_after":[int(receiver(v).sum()) for v in ends],
            "writer_seeds_traced":len(ends[0])}


def summarize(root,grid,config):
    q15=np.load(root/f"{grid}-q15-step0.02.npz")
    heights=q15['heights'];maps=q15['maps'];nx,ny,_=GRIDS[grid]
    area=4/nx*6/ny
    from search import ceiling
    return {"q15_half_step":row(score(maps[1:],heights[1:],config[None,:])[0]),
            "ceiling_q15":ceiling(maps),
            "strict_area_at_source_plane":float(maps[0,0].sum()*area),
            "strict_area_range_across_source_layers":[float(v(maps[1:,0].sum(axis=(1,2)))*area) for v in (np.min,np.max)],
            "source_plane_strict_area_in_mesh_cells":float(maps[0,0].sum()),
            "source_plane_strict_peak_cell_fraction":float(maps[0,0].max())}


if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("root",type=Path);p.add_argument("grid",choices=DECIDING)
    p.add_argument("--draws",type=int,default=24000);args=p.parse_args()
    config=family()[json.loads((args.root/"selection.json").read_text())["winner_index"]]
    report=audit(args.root,args.grid,config,args.draws)
    report.update(summarize(args.root,args.grid,config))
    (args.root/f"validation-{args.grid}.json").write_text(json.dumps(report,indent=2)+"\n")
    print(json.dumps(report),flush=True)
