import argparse
import json
import os
import sys
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from ecinv import analyze_record


def load(path):
    with open(path) as fh:
        data = json.load(fh)
    if isinstance(data, dict):
        data = data.get("curves") or data.get("instances") or [data]
    return data


def brief(rec, r):
    if not r["valid"]:
        return {"id": rec.get("id"), "valid": False, "errors": r["errors"]}
    return {
        "id": rec.get("id"),
        "p_bits": r["input"]["p"].bit_length(),
        "trace": r["trace"],
        "anomalous": r["anomalous"],
        "supersingular": r["supersingular"],
        "n_prime": r["n_primality"] != "composite",
        "order_certificate": r["order_certificate"].split(":")[0],
        "largest_prime_factor": r["largest_prime_factor"],
        "embedding_degree_le_B": r["embedding_degree"],
        "twist_order": r["twist"]["order"],
        "twist_largest_prime_factor": r["twist"]["largest_prime_factor"],
        "twist_cofactor": r["twist"]["cofactor"],
        "cm_fundamental_discriminant": r["cm"].get("fundamental_discriminant"),
        "cm_log2_abs_DK": r["cm"].get("log2_abs_fundamental_discriminant"),
        "frobenius_conductor": r["cm"].get("frobenius_conductor"),
        "flags": r["flags"],
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--instances", default=os.path.join(HERE, "instances.json"))
    ap.add_argument("--out", default=os.path.join(HERE, "profiles.json"))
    args = ap.parse_args()

    suite = unittest.defaultTestLoader.loadTestsFromName("test_ecinv")
    res = unittest.TextTestRunner(stream=sys.stderr, verbosity=1).run(suite)

    sets = {"standins": load(os.path.join(HERE, "standins.json"))}
    if os.path.exists(args.instances):
        sets["instances"] = load(args.instances)
    profiles = {k: [brief(rec, analyze_record(rec)) for rec in v] for k, v in sets.items()}
    with open(args.out, "w") as fh:
        json.dump(profiles, fh, indent=1)
    for name, rows in profiles.items():
        print(f"## {name}")
        for row in rows:
            print(json.dumps(row))

    def summary(rows):
        return {
            "count": len(rows),
            "valid": sum(r.get("valid", True) is True for r in rows),
            "certified": sum(r.get("order_certificate") == "rigorous" for r in rows),
            "generic": sum("generic" in r.get("flags", []) for r in rows),
            "special": sorted({f for r in rows for f in r.get("flags", [])
                               if f in ("anomalous", "supersingular", "low_embedding_degree",
                                        "cm_class_number_one", "small_cm_discriminant")}),
        }

    out = {"tests_run": res.testsRun, "tests_passed": res.wasSuccessful()}
    for k, rows in profiles.items():
        for kk, vv in summary(rows).items():
            out[f"{k}_{kk}"] = vv
    out["instances_profiled"] = "instances" in profiles
    print(json.dumps(out))


if __name__ == "__main__":
    main()
