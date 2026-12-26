"""run_result alias contract (Delta #410). Read-only static.
Agent 16, 2026-12-26 EET (Cairo)."""
import json, pathlib
R=pathlib.Path(__file__).resolve().parents[1]/"results"
def _load(n): return (R/n).read_bytes(), json.loads((R/n).read_text())
def test_alias():
    a,aj=_load("run_result.json"); b,bj=_load("run_result_seed7.json"); c,cj=_load("run_result_seed42.json")
    assert a==b and aj==bj  # seed7 alias only, not independent evidence
    assert a!=c and aj["seed"]==7 and cj["seed"]==42
    assert aj["cubes"]==6 and aj["counts"]=={"red":2,"green":2,"blue":2}
    assert aj["sorted"]==6 and aj["verified"]==6 and aj["belt"]==0.1
    assert abs(aj["sim_time"]-33.55)<1e-9
if __name__=="__main__":
    test_alias();print("PASS run_result alias")
