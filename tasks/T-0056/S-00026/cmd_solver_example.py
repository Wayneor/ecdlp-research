import json
import random
import sys

from ec import Curve
from solvers import bsgs

req = json.loads(sys.stdin.read())
E = Curve(req["p"], req["a"], req["b"])
P, Q = (req["Px"], req["Py"]), (req["Qx"], req["Qy"])
k = bsgs(E, P, Q, req["n"], random.Random(req["seed"]))
print(json.dumps({"k": k, "ops": E.ops["main"], "setup_ops": E.ops["setup"]}))
