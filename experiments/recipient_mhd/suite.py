"""Run a balanced set of independent Athena++ writer histories (one core per process)."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from itertools import product
from pathlib import Path
import random

from simulation import FINE, PILOT, run

ARMS = ("switch", "sham", "off")
HISTORIES = list(product((1,-1), (1,-1), (0,1)))
DESIGNS = {"base": (PILOT,.24,.22), "fine": (FINE,.24,.22),
           "narrow": (PILOT,.20,.18), "broad": (PILOT,.28,.26)}


# Predeclared independent draws from a bounded family of sheet/patch geometries.
RANDOM_DESIGNS = [f"holdout{k}" for k in range(1,7)]
PATCH_CENTERS = {d:1.35 for d in DESIGNS}
sampler = random.Random(92174)
for name in RANDOM_DESIGNS:
    DESIGNS[name] = (PILOT,sampler.uniform(.20,.28),sampler.uniform(.18,.26))
    PATCH_CENTERS[name] = sampler.uniform(1.20,1.50)


def label(arm, u, v, rev):
    return f"{arm}_{u}_{v}_{rev}"


def generate(task):
    root,design,arm,u,v,rev=task
    shape,width,peak=DESIGNS[design]
    folder=root/design/label(arm,u,v,rev)
    if (folder/"frame999.bin").exists():return
    run(folder,shape=shape,spacing=.25,amplitude=1.1,sign_u=u,sign_v=v,reversed=rev,
        sheet_width=width,eta_peak=0 if arm=="sham" else peak,
        patch_y=PATCH_CENTERS[design]-(3 if arm=="off" else 0))


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("root",type=Path);p.add_argument("designs",nargs="+",choices=DESIGNS)
    p.add_argument("--jobs",type=int,default=7)
    args=p.parse_args()
    tasks=[]
    for design in args.designs:
        group=[(args.root,design,arm,*h) for arm in ARMS for h in HISTORIES]
        random.Random(6173).shuffle(group)
        tasks.extend(group)
    with ThreadPoolExecutor(args.jobs) as pool:
        for _ in pool.map(generate,tasks):pass
