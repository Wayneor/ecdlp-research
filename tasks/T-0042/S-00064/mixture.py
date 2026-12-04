"""Exact conditional field law for a uniform eight-prime control population."""
from fractions import Fraction


def mixture(sampling):
    rows = []
    for row in sampling["rows"]:
        pop = row["populations"]["production_numeric"]
        if pop["classes"]:
            p = row["p"]
            acceptance = Fraction(pop["models"],p*p)
            assert acceptance == Fraction(pop["per_draw_model_mass"])
            assert pop["tv_classes"] == "0" and pop["tv_orders"] == "0"
            rows.append((p,acceptance,pop["classes"],pop["models"]))
    assert len(rows)==8 and sum(r[2] for r in rows)==118 and sum(r[3] for r in rows)==26428
    result={}
    for attempts in (1,40,400):
        successes = [1-(1-A)**attempts for _,A,_,_ in rows]
        total=sum(successes)
        shares=[s/total for s in successes]
        assert sum(shares)==1
        # All probabilities are exact fractions until final presentation.
        tv=sum(abs(f-Fraction(1,len(rows))) for f in shares)/2
        result[str(attempts)]={"tv_vs_uniform":float(tv),"field_shares":[float(x) for x in shares]}
    return {"field_order":[r[0] for r in rows],"eligibility":[str(r[1]) for r in rows],
            "attempt_limits":result}
