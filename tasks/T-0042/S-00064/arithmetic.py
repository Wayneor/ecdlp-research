"""Matched timing blocks for public field arithmetic in CPython; no external libraries."""
import argparse
from datetime import datetime, timezone
import gc
import hashlib
import json
import platform
import random
import statistics
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent
KERNELS = ("multiply","square","cubic")


def multiply(rows, p):
    return [(x*y)%p for x,y in rows]


def square(rows, p):
    return [(x*x)%p for x,_ in rows]


def cubic(rows, p):
    return [(((x*x+7)%p)*x+y)%p for x,y in rows]


def inputs(moduli):
    rng = random.Random(420056)
    sample = [(rng.getrandbits(256),rng.getrandbits(256)) for _ in range(1024)]
    data = {}
    digest = hashlib.sha256()
    for spec in moduli:
        p = int(spec["p"])
        rows = [((a*p)>>256, (b*p)>>256) for a,b in sample]
        for kind,actual in zip(KERNELS,[multiply(rows,p),square(rows,p),cubic(rows,p)]):
            if kind=="multiply":
                expected = [divmod(x*y,p)[1] for x,y in rows]
            elif kind=="square":
                expected = [pow(x,2,p) for x,_ in rows]
            else:
                expected = [(pow(x,3,p)+7*x+y)%p for x,y in rows]
            assert actual == expected
            for v in expected:
                digest.update(v.to_bytes(32,"big"))
        data[spec["label"]] = (rows,p)
    return data,digest.hexdigest()


def measure(data, order_seed, blocks, repetitions):
    rng = random.Random(order_seed)
    funcs = dict(zip(KERNELS,(multiply,square,cubic)))
    trials = [(label,kind) for label in data for kind in KERNELS]
    saved = []
    for label,kind in trials:
        funcs[kind](*data[label])
    enabled = gc.isenabled()
    gc.disable()
    try:
        for _ in range(blocks):
            order = trials.copy()
            rng.shuffle(order)
            row = {}
            for label,kind in order:
                f = funcs[kind]
                args = data[label]
                start = time.perf_counter_ns()
                for _ in range(repetitions):
                    f(*args)
                row[f"{label}/{kind}"] = time.perf_counter_ns()-start
            saved.append(row)
    finally:
        if enabled:
            gc.enable()
    return saved


def analyze(raw, reps, labels):
    ref = "I-001"
    near = [label for label in labels if label.startswith("near")]
    stats = {}
    for k in KERNELS:
        main = f"{ref}/{k}"
        paired = [r[main]/statistics.median(r[f"{label}/{k}"] for label in near) for r in raw]
        scaled = [r[main]/r[f"scale-64/{k}"] for r in raw]
        q = statistics.quantiles(paired,n=4,method="inclusive")
        stats[k] = dict(target_ns_per_eval=statistics.median(r[main] for r in raw)/(1024*reps),
                        paired_to_controls=statistics.median(paired),paired_control_iqr=[q[0],q[2]],
                        paired_to_scale64=statistics.median(scaled))
    return stats


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output",type=Path)
    parser.add_argument("--order-seed",type=int,default=3242001)
    parser.add_argument("--blocks",type=int,default=31)
    parser.add_argument("--reps",type=int,default=8)
    args = parser.parse_args()
    moduli=json.loads((ROOT/"moduli.json").read_text(encoding="utf8"))
    data,digest=inputs(moduli)
    began=datetime.now(timezone.utc).isoformat()
    raw=measure(data,args.order_seed,args.blocks,args.reps)
    measured=dict(started_utc=began,finished_utc=datetime.now(timezone.utc).isoformat(),
                  version=sys.version,platform=platform.platform(),bits_per_digit=sys.int_info.bits_per_digit,
                  order_seed=args.order_seed,blocks=args.blocks,repetitions=args.reps,vector_size=1024,
                  results_digest=digest,raw_ns=raw,summary=analyze(raw,args.reps,data))
    if args.output:
        args.output.write_text(json.dumps(measured,indent=2)+"\n",encoding="utf8")
    print(json.dumps(measured["summary"]))
