# Phase 0B: a second, separate group test

**Designed after the 25 Phase 0 grades were seen, because of faults they exposed.** It never replaces a Phase 0 grade. Rules: `prereg/phase0b_rules.md`,
`prereg/phase0b_identity_rule.md`, `prereg/phase0b_realsky_plan.md`. Final check on made-up skies: `prereg/phase0b_validation.md`.

- `phase0b_finder.py`: the frozen finder (version E). Its text still says "private prototype", because changing a letter would change its fingerprint.
- `phase0b_sim.py`, `phase0b_stress.py`, `phase0b_validate.py`: made-up skies and the one-time final check (`phase0b_validation_final_*.csv`).
- `phase0b_selfcheck.py`: accuracy checks of the code.
- `phase0b_dev_*.py`, `phase0b_local.py`, `phase0b_finder_versionB.py`: development. Versions A and B are kept as records; `phase0b_sim_*.csv` and
  `phase0b_stress_*.csv` come from them, so today's scripts don't reproduce those files. Seeds and results are in the rules, section 4.
- `phase0b_named_clusters.py`, `phase0b_cluster_distances.py`: clusters Markarian named, from Hunt & Reffert 2023 (A&A 673, A114; VizieR J/A+A/673/A114).
- `phase0b_q25_table.py`, `phase0b_realsky_fields.py`, `phase0b_realsky.py`: real-sky test on associations of Quintana et al. 2025 (arXiv:2512.05854).
- Paths in frozen files and older notes may say `drafts/`, where this work was done before it was published.
- `phase0b_realsky_complete.py`, `phase0b_realsky_after.py`: completeness check before the real-sky test, and checks made after it. Result: `results/phase0b_realsky.md`.
- `exam2/`: second real-sky exam with a stricter matching rule (plan: `prereg/phase0b_exam2_plan.md`).
