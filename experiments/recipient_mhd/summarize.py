"""Collect all balanced cases and compute signed contrasts over whole geometries."""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy.stats import t

from suite import ARMS, DESIGNS, HISTORIES, RANDOM_DESIGNS, PATCH_CENTERS, label


def contrast(rows, key):
    return float(sum(r["u"]*r["v"]*(1-2*r["reverse"])*r[key] for r in rows)/4)


def reduce_cases(rows):
    arm={a:[r for r in rows if r["arm"]==a] for a in ARMS}
    for rr in arm.values():
        assert {(r['u'],r['v'],r['reverse']) for r in rr}==set(HISTORIES)
    contrasts={a:contrast(arm[a],"score") for a in ARMS}
    ray={a:contrast(arm[a],"post_split") for a in ARMS}
    centroid={a:contrast(arm[a],"post_centroid_x") for a in ARMS}
    return {"ray_on_sham":ray["switch"]-ray["sham"],
            "ray_centroid_on_sham":centroid["switch"]-centroid["sham"],
            "on_sham":contrasts['switch']-contrasts['sham'],
            "on_off":contrasts['switch']-contrasts['off'],
            "on":contrasts['switch'],"sham":contrasts['sham'],"off":contrasts['off'],
            "pre_order":contrast(arm['switch'],'pre_score'),
            "switch_link_min":min(r['post_seed_fraction'] for r in arm['switch']),
            "switch_link_max":max(r['post_seed_fraction'] for r in arm['switch']),
            "control_link_max":max(r['post_seed_fraction'] for a in ('sham','off') for r in arm[a]),
            "pre_link_max":max(r['pre_seed_fraction'] for r in rows),
            "quiet_ratio_max":max(r['quiet_kinetic_max'] for r in rows),
            "quiet_magnetic_change_max":max(r['quiet_field_change_max'] for r in rows),
            "boundary_time_min":min(r['boundary_time'] for r in rows),
            "max_div_b":max(r['max_div_b'] for r in rows),
            "trace_step_change_max":max(r['trace_step_change'] for r in rows),
            "gate_failures":sum(not r['physical_gates'] for r in rows)}


def ci(x):
    v=np.array(x);mean=float(v.mean())
    delta=t.ppf(.975,len(v)-1)*v.std(ddof=1)/np.sqrt(len(v))
    return {"mean":mean,"low":float(mean-delta),"high":float(mean+delta),"n":len(v)}


def collect(root,out):
    cases=[]
    summary={}
    for d,(shape,width,eta) in DESIGNS.items():
        rr=[]
        for arm in ARMS:
            for u,v,rev in HISTORIES:
                raw=json.loads((root/d/label(arm,u,v,rev)/"metrics.json").read_text())
                iso=raw.pop("isolated");before=raw.pop("before_switch")
                raw.update(json.loads((root/d/label(arm,u,v,rev)/"rays.json").read_text()))
                raw.update(iso);raw['pre_score']=before['score'];raw["pre_captured"]=before["captured"]
                raw["physical_gates"]=bool(raw['pre_seed_fraction']<=.05 and
                    (raw['post_seed_fraction']>=.15 if arm=='switch' else raw['post_seed_fraction']<=.05)
                    and raw['boundary_time']>.70 and raw['quiet_kinetic_max']<.002
                    and raw['quiet_field_change_max']<.0001)
                rr.append(raw)
        cases.extend(rr)
        summary[d]={"shape":shape,"width":width,"eta":eta,"patch_y":PATCH_CENTERS[d],**reduce_cases(rr)}
    out.mkdir(parents=True,exist_ok=True)
    with (out/"cases.csv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(cases[0]),lineterminator="\n")
        w.writeheader();w.writerows(cases)
    intervals={k:ci([summary[d][k] for d in RANDOM_DESIGNS]) for k in ("on_sham","on_off","pre_order","ray_on_sham","ray_centroid_on_sham")}
    (out/"summary.json").write_text(json.dumps({"designs":summary,"held_out_95pct":intervals},indent=2)+"\n")
    secondary={"sensitivity":json.loads((root/"calibration.json").read_text()),
               "registration":json.loads((root/"registration.json").read_text()),
               "writer":json.loads((root/"donor.json").read_text()),
               "tagged":{d:json.loads((root/d/"tagged-comparison.json").read_text()) for d in DESIGNS}}
    (out/"diagnostics.json").write_text(json.dumps(secondary,indent=2)+"\n")
    return cases, summary, intervals


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("root",type=Path);p.add_argument("out",type=Path)
    a=p.parse_args();_,s,i=collect(a.root,a.out)
    for d,v in s.items(): print(d,v['on_sham'],v['on_off'],v['gate_failures'])
    print(i)
