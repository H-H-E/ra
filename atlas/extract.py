"""Export a compact plot of 225 fixed writer trajectories from untwisted checkpoints."""
import argparse
import base64
import json
from pathlib import Path
import sys
import numpy as np

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"experiments/recipient_mhd/focused"))
from maps import GRIDS, receiver, trace
from simulation import magnetic, read, source_seeds


def extract(new,old,out):
    data={}
    for grid,shape in GRIDS.items():
        folder=old/f'cal-{grid}-switch' if grid in ('base','fine') else new/grid
        if not (folder/'log').exists() or 'zone-cycles/cpu_second' not in (folder/'log').read_text():
            continue
        field=magnetic(read(folder/'frame999.bin',shape))
        p=source_seeds()
        heights=np.linspace(0,6,33)
        values=[p[:,1].copy()]
        for z0,z1 in zip(heights,heights[1:]):
            p=trace(field,p,z0,z1,.02)
            values.append(p[:,1].copy())
        ys=np.rint(np.array(values).T*1000).astype('<i2')
        data[grid]={'shape':list(shape),'n':len(p),'samples':len(heights),
                    'y':base64.b64encode(ys.tobytes()).decode(),
                    'receiver':''.join('1' if flag else '0' for flag in receiver(p)),
                    'x_final':np.round(p[:,0],4).tolist()}
    out.write_text(json.dumps(data,separators=(',',':'))+'\n')
    print({g:v['receiver'].count('1') for g,v in data.items()})


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('new',type=Path);p.add_argument('old',type=Path);p.add_argument('out',type=Path)
    a=p.parse_args();extract(a.new,a.old,a.out)
