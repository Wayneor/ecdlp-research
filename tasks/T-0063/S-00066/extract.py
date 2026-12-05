"""Extract only published aggregate observations; no underlying solver is executed."""
import json
import sys
from pathlib import Path


def extract(pairing_path, baseline_path):
    pair, baseline = [
        json.loads(Path(path).read_text(encoding="utf-8-sig"))["submission"]
        for path in (pairing_path, baseline_path)
    ]
    assert (pair["id"], baseline["id"]) == ("S-00033", "S-00005")
    assert pair["status"] == baseline["status"] == "verified"
    return {
        "sources": {s["id"]: s["digest"] for s in (pair, baseline)},
        "paired": [
            {key: row[key] for key in ("bits", "targets", "geo_speedup_ops", "geo_speedup_steps")}
            for row in pair["results"]["per_bit"]
        ],
        "published_ops": pair["results"]["geo_speedup_ops"],
        "published_steps": pair["results"]["geo_speedup_steps"],
        "baseline": [
            {key: row[key] for key in ("instance", "runs", "mean", "std", "min", "max")}
            for row in baseline["results"]["table"]
        ],
    }


if __name__ == "__main__":
    print(json.dumps(extract(*sys.argv[1:]), indent=2))
