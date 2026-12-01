"""Check endpoint controls and the translation symmetry of the no-write calibration."""
import argparse
import json
from pathlib import Path
import numpy as np

from maps import GRIDS, receiver, trace
from simulation import magnetic, read


def inspect(root,oldroot,grid):
    shape=GRIDS[grid]
    nx,ny,nz=shape
    old_grid=grid in ('base','fine')
    path=(oldroot/f'cal-{grid}-switch') if old_grid else root/grid
    shampath=(oldroot/f'cal-{grid}-sham') if old_grid else root/(grid+'-sham')
    pre=magnetic(read(path/'frame013.bin',shape))
    post=magnetic(read(path/'frame999.bin',shape))
    sham=magnetic(read(shampath/'frame999.bin',shape))
    # A half-period translation is exact for the zero-twist initial and boundary
    # data and moves the resistive patch to the off-path center (-1.65).
    off=np.roll(post,ny//2,axis=2)
    x,y=np.meshgrid(np.linspace(.23,.51,15),np.linspace(-.14,.14,15))
    p=np.column_stack((x.ravel(),y.ravel()))
    result={'writer_seeds':len(p),'in_C':{}}
    for name,b in [('pre',pre),('switch',post),('sham',sham),('off_translated',off)]:
        result['in_C'][name]=int(receiver(trace(b,p,0.,6.,.02)).sum())
    if old_grid:
        direct=magnetic(read(oldroot/f'cal-{grid}-off/frame999.bin',shape))
        result['max_B_abs_error_direct_vs_translated_off']=float(np.max(abs(direct-off)))
        result['in_C']['off_direct']=int(receiver(trace(direct,p,0.,6.,.02)).sum())
    return result


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('root',type=Path);p.add_argument('oldroot',type=Path)
    args=p.parse_args()
    ctrls={g:inspect(args.root,args.oldroot,g) for g in GRIDS}
    (args.root/'controls.json').write_text(json.dumps(ctrls,indent=2)+'\n')
    print(json.dumps(ctrls,indent=2))
