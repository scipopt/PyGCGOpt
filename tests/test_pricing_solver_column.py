"""Regression test: a Python pricing solver that creates columns with
GCGPricingModel.createGcgCol.

createGcgCol used to look up the GCG pricer in the *pricing* problem
(GCGpricerGetGcg(pricingprob)), which has no such pricer, and dereferenced
NULL: every Python pricing solver that created a column crashed the process.

The model is solved in a child process so that a crash fails this test
instead of killing the test session.
"""
import json
import subprocess
import sys

from pygcgopt import Model, PricingSolver, GCG_PRICINGSTATUS
from pyscipopt import SCIP_PARAMSETTING

# 2 blocks x 3 items; each block picks at most one item; items 0 and 1 must be
# covered.  Optimum: block 0 takes item 0 (cost 1), block 1 takes item 1 (cost 2).
COST = [[1.0, 4.0, 9.0], [3.0, 2.0, 9.0]]
OPTIMUM = 3.0


class SingleItemPricer(PricingSolver):
    """Exact pricing for 'pick at most one item' blocks.

    Like GCG's built-in exact solvers, it always hands GCG the optimal pricing
    solution (best single item, or the all-zero point) when reporting OPTIMAL.
    """

    def __init__(self):
        self.ncols = 0

    def solve(self, pricingprob, probnr, dualsolconv):
        variables = pricingprob.getVars(transformed=False)
        best = min(variables, key=lambda v: v.getObj())
        obj = best.getObj()
        col = pricingprob.createGcgCol(probnr, [best], [1.0 if obj < 0 else 0.0],
                                       False, pricingprob.infinity())
        self.model.getMasterProb().addCol(col)
        self.ncols += 1
        return {"status": GCG_PRICINGSTATUS.OPTIMAL, "lowerbound": min(0.0, obj)}


def solve_with_python_pricer():
    m = Model()
    m.hideOutput()
    x = {(b, i): m.addVar(name=f"x_{b}_{i}", vtype="B", obj=COST[b][i])
         for b in range(2) for i in range(3)}
    blocks = [[m.addCons(sum(x[b, i] for i in range(3)) <= 1, name=f"block_{b}")]
              for b in range(2)]
    linking = [m.addCons(x[0, i] + x[1, i] >= 1, name=f"cover_{i}") for i in range(2)]
    m.addDecompositionFromConss(linking, *blocks)

    pricer = SingleItemPricer()
    m.includePricingSolver(pricer, "singleitem", "test pricing solver", priority=1000,
                           heuristicEnabled=False, exactEnabled=True)
    # force column generation: otherwise GCG may close this tiny model with the
    # original problem's root LP and heuristics without calling any pricer
    m.setParam("lp/solvefreq", -1)
    m.setHeuristics(SCIP_PARAMSETTING.OFF)
    m.optimize()
    return {"status": m.getStatus(), "obj": m.getObjVal(), "ncols": pricer.ncols}


def test_python_pricing_solver_creates_columns():
    proc = subprocess.run([sys.executable, __file__], capture_output=True, text=True,
                          timeout=300)
    assert proc.returncode == 0, (
        f"child process failed with return code {proc.returncode} "
        f"(negative = killed by signal)\n{proc.stderr[-2000:]}")
    result = json.loads(proc.stdout.strip().splitlines()[-1])
    assert result["status"] == "optimal"
    assert abs(result["obj"] - OPTIMUM) < 1e-6
    assert result["ncols"] > 0, "the Python pricing solver created no column"


if __name__ == "__main__":
    print(json.dumps(solve_with_python_pricer()))
