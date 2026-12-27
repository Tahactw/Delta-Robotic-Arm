"""Exact static contract for analytic_matrix.csv (Delta #630).
Agent 16, 2026-12-27 EET (Cairo). Static bytes/text only, no sim.
"""
import hashlib, pathlib

SRC = pathlib.Path(__file__).resolve().parents[1] / "results/analytic_matrix.csv"
HEADER = "source,belt_speed_mm_s,cube_mass_g,arrival_gap_s,speed_scale,spacing_mm,cubes,cycle_s,pick_window_s,max_throughput_cubes_per_min,stream_length_m,belt_length_m,suction_cap_n,payload_weight_n,suction_margin_x,payload_torque_increment_nm,torque_cap_nm,feasible_analytic,binding_constraints"
FIRST = "analytic_model_not_gazebo,100,50,4.6,1.0,460,12,8.73,3.5,6.9,5.69,6.04,8.0,0.49,16.31,0.011,1.4,False,arrival_gap_below_cycle"
LAST = "analytic_model_not_gazebo,200,500,11.0,1.0,2200,12,8.73,1.75,5.5,23.64,23.99,10.91,4.91,2.22,0.106,1.4,True,none"

def test_contract():
    b = SRC.read_bytes()
    assert len(b) == 6324, len(b)
    assert hashlib.sha256(b).hexdigest() == "0a37e91ebc981f415421f5aed7c42fb2d6e1cf3dcb2834af1f798f8e9d51ae53"
    lines = b.decode().splitlines()
    assert len(lines) == 49, len(lines)
    assert lines[0] == HEADER
    assert lines[1] == FIRST
    assert lines[-1] == LAST

if __name__ == "__main__":
    test_contract()
    print("PASS analytic matrix csv exact contract")
