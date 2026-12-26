"""analytic_matrix.csv labelling/schema (#269). Analytic rows are not measurements."""
import csv, math, os, unittest
PATH=os.path.join(os.path.dirname(__file__),"..","results","analytic_matrix.csv")
HEADER="source,belt_speed_mm_s,cube_mass_g,arrival_gap_s,speed_scale,spacing_mm,cubes,cycle_s,pick_window_s,max_throughput_cubes_per_min,stream_length_m,belt_length_m,suction_cap_n,payload_weight_n,suction_margin_x,payload_torque_increment_nm,torque_cap_nm,feasible_analytic,binding_constraints".split(",")
def check(rows):
    for r in rows:
        assert r["source"]=="analytic_model_not_gazebo", r
        for k,v in r.items():
            if k in ("source","feasible_analytic","binding_constraints"): continue
            assert math.isfinite(float(v)), (k,v)
        assert 0<float(r["belt_speed_mm_s"])<=1000
        assert 0<float(r["cube_mass_g"])<=500
        assert 0<float(r["arrival_gap_s"])<=60
        assert float(r["torque_cap_nm"])==1.4
        assert r["feasible_analytic"] in ("True","False")
class TestAnalyticMatrix(unittest.TestCase):
    def test_committed(self):
        with open(PATH,newline="") as f:
            reader=csv.DictReader(f); self.assertEqual(reader.fieldnames,HEADER); rows=list(reader)
        self.assertTrue(rows); check(rows)
    def test_unlabelled_mutation_fails(self):
        with open(PATH,newline="") as f: rows=list(csv.DictReader(f))
        rows[0]=dict(rows[0],source="gazebo_measured")
        with self.assertRaises(AssertionError): check(rows)
if __name__=="__main__": unittest.main(verbosity=2)
