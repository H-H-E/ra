"""Search for small feasible islands between quadrature points on the writer boundary."""
import argparse
from functools import lru_cache
import json
from pathlib import Path
import numpy as np
from scipy.optimize import minimize

from maps import GRIDS, trace
from simulation import magnetic, read, wrapped_y


def margin(root,oldroot,grid):
    path=root/grid if grid in ("refined","finest") else oldroot/("cal-"+grid+"-switch")
    shape=GRIDS[grid]
    a,b=[magnetic(read(path/f,shape)) for f in ("frame013.bin","frame999.bin")]
    def evaluate(xy):
        source=trace(b,xy,0,4.13,.02)
        final=trace(b,source,4.13,6.,.02)
        prior=trace(a,source,4.13,6.,.02)
        old=trace(a,source,4.13,0.,.02)
        r=np.sqrt(np.minimum((old[:,0]-.225)**2,(old[:,0]-.525)**2)+wrapped_y(old[:,1])**2)
        return np.column_stack((r-.59,.28-abs(final[:,0]-.25),
                                .55-abs(wrapped_y(final[:,1]-2.8)),
                                .28-abs(prior[:,0]-.25),.55-abs(wrapped_y(prior[:,1]-2.8))))
    x,y=np.meshgrid(np.linspace(.23,.51,65),np.linspace(-.14,.14,65))
    p=np.column_stack((x.ravel(),y.ravel()));ev=evaluate(p)
    feasible=np.all(ev[:,1:]>=0,axis=1)
    if not feasible.any():
        raise ValueError("no feasible writer seed for boundary search")
    fp=p[feasible];v=ev[feasible,0]
    # Use the best seed in each of 16 bins. Keep the best feasible sampled seed.
    starts=[]
    for chunk in np.array_split(np.argsort(fp[:,0]),4):
        for ids in np.array_split(chunk[np.argsort(fp[chunk,1])],4):
            if len(ids):starts.append(fp[ids[np.argmax(v[ids])]])
    @lru_cache(maxsize=512)
    def one(x,y):
        return evaluate(np.array([[x,y]]))[0]
    outcomes=[]
    best=fp[np.argmax(v)]
    for s in starts:
        res=minimize(lambda q:-one(*q)[0],s,method="SLSQP",
                     bounds=[(.23,.51),(-.14,.14)],
                     constraints=[{"type":"ineq","fun":lambda q:one(*q)[1:]}],
                     options={"ftol":1e-11,"maxiter":80})
        ok=bool(np.min(one(*res.x)[1:])>=-1e-7)
        outcomes.append({"solver_success":bool(res.success),"feasible_within_1e-7":ok})
        if ok and one(*res.x)[0]>one(*best)[0]:best=res.x
    return {"best_seed":best.tolist(),"max_found_clearance":float(one(*best)[0]),
            "min_receiver_boundary_clearance":float(min(one(*best)[1:])),
            "starting_points":len(starts),"feasible_returns":sum(o['feasible_within_1e-7'] for o in outcomes),
            "successful_terminations":sum(o['solver_success'] for o in outcomes)}


if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument('root',type=Path);p.add_argument('oldroot',type=Path)
    p.add_argument('grid',choices=GRIDS);args=p.parse_args()
    data=margin(args.root,args.oldroot,args.grid)
    (args.root/f'margin-{args.grid}.json').write_text(json.dumps(data,indent=2)+'\n')
    print(args.grid,data,flush=True)
