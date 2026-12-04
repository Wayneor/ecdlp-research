"""Reproduce the exact enumeration and reanalyze the frozen measurements."""
from contextlib import redirect_stdout
from datetime import datetime
from fractions import Fraction
import io
import json
from pathlib import Path
import arithmetic
import mixture
import sampling_audit

ROOT=Path(__file__).resolve().parent
def load(name):
    return json.loads((ROOT/name).read_text(encoding="utf-8-sig"))


def verify():
    stream=io.StringIO()
    with redirect_stdout(stream):
        sampling_audit.main()
    samples=json.loads(stream.getvalue())
    assert samples==load("sampling_result.json")
    field=mixture.mixture(samples)
    assert samples["public"]["stabilizer"]==2
    r=field["attempt_limits"]
    assert r["1"]["tv_vs_uniform"]>r["40"]["tv_vs_uniform"]>r["400"]["tv_vs_uniform"]>0
    specs=load("moduli.json")
    data,digest=arithmetic.inputs(specs)
    names=list(data)
    expected_cells={label+"/"+k for label in names for k in arithmetic.KERNELS}
    starts=[]
    decisions=[]
    ratios=[]
    for session, filename in enumerate(["timing-a.json","held-1.json","held-2.json","held-3.json"]):
        record=load(filename)
        raw=record["raw_ns"]
        assert record["order_seed"]==3242001+session and len(raw)==record["blocks"]==31
        assert record["vector_size"]==1024 and record["repetitions"]==8 and record["results_digest"]==digest
        assert all(set(block)==expected_cells and min(block.values())>0 for block in raw)
        summary=arithmetic.analyze(raw,record["repetitions"],names)
        assert summary==record["summary"]
        if session:
            starts.append(datetime.fromisoformat(record["started_utc"]))
            by_kernel={}
            for kind in arithmetic.KERNELS:
                # The cutoff decision follows exactly from the sorted within-block
                # ratios. Four controls give twice their median as an integer.
                exact=[]
                for block in raw:
                    c=sorted(block[k+"/"+kind] for k in names if k.startswith("near"))
                    exact.append(Fraction(2*block["I-001/"+kind],c[1]+c[2]))
                median=sorted(exact)[len(exact)//2]
                assert abs(float(median)-summary[kind]["paired_to_controls"])<1e-12
                decisions.append(Fraction(9,10)<=median<=Fraction(11,10))
                by_kernel[kind]=str(median)
            ratios.append(by_kernel)
    assert all((b-a).total_seconds()>=300 for a,b in zip(starts,starts[1:]))
    return {"ok":True,"field_count":samples["field_count"],
            "smooth_models":sum(r["populations"]["all"]["models"] for r in samples["rows"]),
            "eligible_classes":sum(r["populations"]["production_numeric"]["classes"] for r in samples["rows"]),
            "held_out_ratios_checked":len(decisions),"held_out_ratios_passing":sum(decisions),
            "joint_prediction_holds":all(decisions),"arithmetic_digest":digest}


if __name__=="__main__":
    print(json.dumps(verify()))
