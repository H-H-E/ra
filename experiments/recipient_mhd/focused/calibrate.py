"""Generate untwisted transfer and sham checkpoints on the two deciding meshes."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from itertools import product
from pathlib import Path
from maps import GRIDS
from simulation import run


def compute(root,grid,arm):
    directory=root/(grid if arm=="switch" else grid+"-sham")
    log=directory/"log"
    if (directory/"frame999.bin").is_file() and log.exists() and "zone-cycles/cpu_second" in log.read_text():
        return
    run(directory,GRIDS[grid],spacing=.25,amplitude=0.,sheet_width=.24,
        eta_peak=.22 if arm=="switch" else 0.,patch_y=1.35)
    print("finished",grid,arm,flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("root",type=Path);p.add_argument("--jobs",type=int,default=2)
    p.add_argument("--arms",nargs="+",choices=("switch","sham"),default=("switch","sham"))
    args=p.parse_args()
    with ThreadPoolExecutor(args.jobs) as pool:
        tasks=[pool.submit(compute,args.root,g,a) for g,a in product(("refined","finest"),args.arms)]
        for task in tasks:task.result()
