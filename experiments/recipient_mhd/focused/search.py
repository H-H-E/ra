"""Select a common physical pulse without opening any signed simulation output."""
import argparse
from itertools import product
import json
from pathlib import Path

import numpy as np

from maps import GRIDS, kernels

DECIDING=("refined","finest")


def family():
    # The coarser deciding mesh sets the projected minimum diameters for both.
    nx,ny,_=GRIDS["refined"]
    centers=np.array(list(product(np.linspace(.04,.64,31),np.linspace(.65,3.35,91))))
    configs=[]
    for angle in np.deg2rad(np.arange(-90,90,15)):
        cs,sn=np.cos(angle),np.sin(angle)
        h_minor=np.hypot(4/nx*cs,6/ny*sn)
        h_major=np.hypot(4/nx*sn,6/ny*cs)
        for minor,major in product((2.5,3.,4.),(3.5,5.5,7.5)):
            r1=minor*h_minor;r2=major*h_major
            if r2<r1:continue
            widths=np.tile([r1,r2,angle],(len(centers),1))
            configs.append(np.column_stack((centers,widths)))
    return np.vstack(configs)


def score(maps,heights,configs):
    layers,_,ny,nx=maps.shape
    out=np.empty((len(configs),3))
    kernels().score_packets(np.ascontiguousarray(maps),nx,ny,layers,
                            np.ascontiguousarray(heights),np.ascontiguousarray(configs),
                            len(configs),out)
    return out


def ceiling(maps):
    # If each transverse cell has at most 1/k of a layer's pulse energy, the
    # optimum over such weights is the mean of the k highest strict fractions.
    # Maximizing over the source layers also relaxes every vertical constraint.
    ordered=np.sort(maps[1:,0].reshape(len(maps)-1,-1),axis=1)[:,::-1]
    return {str(k):float(ordered[:,:k].mean(axis=1).max()) for k in (1,4,8,16,32)}


def describe(c):
    return dict(zip(("x","y","minor_radius","major_radius","angle_degrees"),
                    [*map(float,c[:4]),float(np.rad2deg(c[4]))]))


def row(v):
    return dict(zip(("strict_overlap","old_writer_overlap","largest_cell_share"),
                    map(float,v)))


def select(root):
    choices=family()
    print("physical configurations",len(choices),flush=True)
    full={};center={};audit={}
    for grid in DECIDING:
        for n in (5,9):
            a=np.load(root/f"{grid}-q{n}-step0.04.npz")
            maps=a["maps"];heights=a["heights"]
            # Score every physical candidate throughout its 3D footprint. This
            # avoids discarding a viable placement based on a single plane.
            full[grid,n]=score(maps[1:],heights[1:],choices)
            if n==9:
                center[grid]=score(maps[:1],heights[:1],choices)
            audit[f"{grid}-q{n}"]=ceiling(maps)
            print("scored",grid,n,flush=True)
    eligible=np.logical_and.reduce([v[:,1]<=.05 for v in full.values()])
    lower=np.minimum.reduce([v[:,0] for v in full.values()])
    if not eligible.any():
        raise ValueError("no contamination-eligible candidate in family")
    # If an entire mesh has zero strict tag, many or all minimax scores tie.
    # Break exact ties by mean coverage so the illustration is still informative.
    mean=np.mean([v[:,0] for v in full.values()],axis=0)
    def choose(mask):
        indices=np.flatnonzero(mask)
        return indices[np.lexsort((-indices,mean[indices],lower[indices]))[-1]]
    winner=choose(eligible)
    convergence=np.ones(len(choices),dtype=bool)
    for grid in DECIDING:
        convergence&=(abs(full[grid,5][:,:2]-full[grid,9][:,:2]).max(axis=1)<=.02)
    agreement=abs(full["refined",9][:,0]-full["finest",9][:,0])<=.05
    passing=eligible & (lower>=.20) & convergence & agreement
    if passing.any():
        winner=choose(passing)
    result={"family_size":len(choices),"n_below_contamination_cap":int(eligible.sum()),
            "n_qualifying":int(passing.sum()),"configuration":describe(choices[winner]),
            "winner_index":int(winner),"n_tied_at_worst_grid_maximum":int(np.sum(eligible & (lower==lower[winner]))),"deciding_grids":{},
            "min_four_estimates":float(lower[winner]),
            "max_joint_overlap_ignoring_old_cap":float(lower.max()),
            "geometry_agreement_q9":float(abs(full["refined",9][winner,0]-full["finest",9][winner,0])),
            "mesh_cell_overlap_ceilings":audit}
    for g in DECIDING:
        v=full[g,9];ok=v[:,1]<=.05
        result["deciding_grids"][g]={"q5":row(full[g,5][winner]),
                                     "q9":row(v[winner]),"center_only_q9":row(center[g][winner]),
                                     "single_grid_best_under_old_cap":float(np.max(v[ok,0]))}
    for g in ("base","fine"):
        a=np.load(root/f"{g}-q9-step0.04.npz")
        result.setdefault("original_grids_at_winner",{})[g]=row(score(a["maps"][1:],a["heights"][1:],choices[winner:winner+1])[0])
    (root/"selection.json").write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps(result,indent=2),flush=True)
    return result


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("root",type=Path)
    select(p.parse_args().root)
