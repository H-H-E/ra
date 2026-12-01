"""Trace the continuum of candidate writer seeds forwards, independent of probe placement."""
import argparse
import json
from pathlib import Path
import numpy as np

from maps import GRIDS, receiver, trace
from simulation import magnetic, read, wrapped_y


def audit(root,oldroot,grid,n):
    shape=GRIDS[grid]
    directory=root/grid if grid in ("refined","finest") else oldroot/("cal-"+grid+"-switch")
    pre,post=[magnetic(read(directory/f,shape)) for f in ("frame013.bin","frame999.bin")]
    axis=(np.arange(n)+.5)/n
    x,y=np.meshgrid(.23+.28*axis,-.14+.28*axis)
    seeds=np.column_stack((x.ravel(),y.ravel()))
    src=trace(post,seeds,0.,4.13,.02)
    wall=trace(post,src,4.13,6.,.02)
    reaches=receiver(wall)
    p=src[reaches]
    oldtop=trace(pre,p,4.13,6.,.02)
    oldbot=trace(pre,p,4.13,0.,.02)
    was_c=receiver(oldtop)
    support_distance=np.sqrt(np.minimum((oldbot[:,0]-.225)**2,(oldbot[:,0]-.525)**2)
                             +wrapped_y(oldbot[:,1])**2)
    formerly_clean=support_distance>=.59
    strict=formerly_clean & was_c
    return {"seeds":len(seeds),"in_C_after":int(reaches.sum()),
            "also_in_C_before":int(was_c.sum()),
            "originally_outside_writer_given_in_C_after":int(formerly_clean.sum()),
            "strict":int(strict.sum()),
            "strict_fraction_of_all_writer_seeds":float(strict.sum()/len(seeds)),
            "largest_old_footpoint_distance_from_nearer_vortex_center_given_both_C":float(support_distance[was_c].max()) if np.any(was_c) else None,
            "old_vortex_radius":.59}


if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument('root',type=Path);p.add_argument('oldroot',type=Path)
    p.add_argument('grid',choices=GRIDS);args=p.parse_args()
    result={str(n):audit(args.root,args.oldroot,args.grid,n) for n in (81,161)}
    (args.root/f'writer-audit-{args.grid}.json').write_text(json.dumps(result,indent=2)+'\n')
    print(args.grid,result,flush=True)
