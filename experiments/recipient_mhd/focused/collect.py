"""Package the numeric outputs and the full source-plane tag maps on the four meshes."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np

from maps import GRIDS
from search import DECIDING, family, row, score
from simulation import axis_values
from validate import packet_weights


def collect(root,out):
    def load(name):return json.loads((root/name).read_text())
    out.mkdir(exist_ok=True,parents=True)
    report=load('selection.json')
    config=family()[report['winner_index']]
    report['validation']={g:load(f'validation-{g}.json') for g in DECIDING}
    report['controls']=load('controls.json')
    report['writer_sampling']={g:load(f'writer-audit-{g}.json') for g in GRIDS}
    report['continuous_boundary_search']={g:load(f'margin-{g}.json') for g in GRIDS}
    report['strict_area_and_overlap']={}
    with (out/'source-cells.csv').open('w') as f:
        writer=csv.writer(f,lineterminator='\n')
        writer.writerow(('grid','ix','iy','x','y','strict_fraction','old_fraction','central_slice_energy_fraction'))
        for grid,shape in GRIDS.items():
            data=np.load(root/f'{grid}-q15-step0.02.npz')
            m=data['maps'];z=data['heights'];nx,ny,_=shape
            area=(24/nx/ny)*m[:,0].sum(axis=(1,2))
            report['strict_area_and_overlap'][grid]={
                'shape':list(shape),'source_plane_area':float(area[0]),
                'layer_heights':z[1:].tolist(),'layer_areas':area[1:].tolist(),
                'focused_packet':row(score(m[1:],z[1:],config[None,:])[0])}
            w=packet_weights(shape,config,z[:1])[0]
            x,y,_=axis_values(shape)
            for j,i in zip(*np.nonzero((m[0,0]>0)|(w>0))):
                writer.writerow((grid,i,j,*[format(v,'.10g') for v in (x[i],y[j],m[0,0,j,i],m[0,1,j,i],w[j,i])]))
    (out/'calibration.json').write_text(json.dumps(report,indent=2)+'\n')


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('root',type=Path);p.add_argument('out',type=Path)
    args=p.parse_args();collect(args.root,args.out)
