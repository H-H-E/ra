"""Publish a research round and rebuild the offline-capable HTML with the standard library."""
import argparse
import base64
import csv
import json
import os
from pathlib import Path
import tempfile

ATLAS=Path(__file__).resolve().parent
ROOT=ATLAS.parent
RESULTS=ROOT/'experiments/recipient_mhd'
P5_SRI='sha384-+4pFSzqrHIcjFoiZQ8s1jUHqNylTGybto+iELDyMA+UQ0UhpTH0B92zF4Bg0mawP'


def read(path):
    return json.loads(path.read_text())


def write_atomic(path,contents):
    with tempfile.NamedTemporaryFile(mode='w',dir=path.parent,delete=False) as file:
        file.write(contents)
        name=file.name
    os.chmod(name,0o644)
    os.replace(name,path)


def build(round_file=None):
    rounds=read(ATLAS/'rounds.json')
    if round_file:
        record=read(round_file)
        if not all(isinstance(record.get(key),str) and record[key] for key in ('id','name','title','description','source','status')):
            raise ValueError('Round requires id, name, title, description, source and status')
        if not (ROOT/record['source']).is_file():
            raise ValueError('Round must reference a published research file')
        prior=next((r for r in rounds if r['id']==record['id']),None)
        if prior and prior!=record:raise ValueError('Round ID already exists with different contents')
        if not prior:rounds.append(record)
    focus=read(RESULTS/'focused/results/calibration.json')
    broad=read(RESULTS/'results/summary.json')
    cells={}
    with (RESULTS/'focused/results/source-cells.csv').open() as file:
        for r in csv.DictReader(file):
            cells.setdefault(r['grid'],[]).append([float(r[k]) for k in
                ('x','y','strict_fraction','central_slice_energy_fraction')])
    data={'cells':cells,'rounds':rounds,'tracks':read(ATLAS/'traces.json'),
          'calibration':focus['strict_area_and_overlap'],'candidates':focus['family_size'],
          'broad':{'ci':broad['held_out_95pct']['on_sham'],
                   'values':[broad['designs'][f'holdout{i}']['on_sham'] for i in range(1,7)]}}
    html=(ATLAS/'template.html').read_text()
    for token,value in {'DATA':json.dumps(data,ensure_ascii=False,separators=(',',':')).replace('<','\\u003c'),
                        'P5HASH':P5_SRI,'APP':(ATLAS/'app.js').read_text(),
                        'FONT':base64.b64encode((ATLAS/'instrument-serif.woff').read_bytes()).decode(),
                        'DISK':base64.b64encode((ATLAS/'solar-disk.jpg').read_bytes()).decode()}.items():
        html=html.replace('@@'+token+'@@',value)
    if round_file:write_atomic(ATLAS/'rounds.json',json.dumps(rounds,ensure_ascii=False,indent=2)+'\n')
    write_atomic(ROOT/'index.html',html)
    return len(rounds)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--round',type=Path)
    args=p.parse_args();print('Built field atlas with',build(args.round),'rounds')
