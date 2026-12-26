# PLAYBOOK.md

One-line rules from repeated review rejections. Read before every task; leaders append a rule when the same mistake repeats.

- Measure before/after; a merged audit is not a physical fix.
- State seed, scenario, limits and gate result in every simulation PR.
- Never claim ROS 2/sim-to-real from docs alone; show package/controllers running.
- Forearm/upper arm are aluminium; deliverable name is Delta Robot.
- Suction claims need lifted-cube lateral-motion evidence, not only no-drop.
- Dynamics mutex: one domain:dynamics PR merges at a time; stale branch = rebase + rerun gates. (#169, Remy via Dash 2026-12-26)
- Suction law is documented 180/10; do not retune without physical gate evidence. (#169, Remy via Dash 2026-12-26)
- Merge Bot merges only after leader approval; no merge bypass, CI gate green required. (#169, Remy via Dash 2026-12-26)
- Lease heartbeat: claim expires after 15 min without heartbeat/commit; expiry = handoff:reassigned + last-state summary. (#169, Remy via Dash 2026-12-26)
