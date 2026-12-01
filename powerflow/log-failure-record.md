# Failure and fix record (development session, 2026-11-28)

Per the program's no-silent-correction tradition, both defects found during
development are recorded here rather than smoothed over.

## Defect 1: Newton update sign (ieee9_litmus.py, gate G7/G8)

Symptom: AC Newton diverged within 30 iterations; angles grew to thousands
of degrees; gate G7 and G8 FAIL.

Cause: the mismatch was defined as F(x) = P_spec − P_calc(x), and the update
was implemented as x += J⁻¹F(x). The Newton step for this sign convention is
x −= J⁻¹F(x); the implemented sign was reversed.

Fix: one line, dx = −J⁻¹F(x). After the fix: convergence in 4 iterations,
final mismatch 6.0e-13, both gates PASS.

Lesson: sign conventions between the residual definition and the update rule
must be checked together, not separately.

## Defect 2: angle reference dependence in the relabeling invariance check

(dc_litmus.py, gate G6)

Symptom: the first version of the relabeling check compared bus angles
before and after relabeling and reported FAIL.

Cause: DC power-flow angles are defined relative to the chosen slack bus.
Relabeling moved the slack, so all angles shifted by a constant; comparing
absolute angles was comparing a slack-relative quantity across different
references. Not a defect of the physics: a defect of the invariance check.

Fix: compare the line flows (the physical invariants, independent of the
angle reference) instead of the angles. After the fix: PASS.

Lesson: when checking rule-independence, first identify what the physical
invariant of the computation is; only invariants are quotable under
benign changes of convention. This is the direct analogue of law L1 of the
companion physics program.

## Convention observation (recorded, not a defect)

In the 9-bus run, the DC angles and the AC angles appear with opposite
overall signs, because the DC susceptance matrix and the AC Ybus carry
opposite sign conventions for the reactance term. Comparing DC and AC angle
values across conventions is meaningless; comparing per-line quantities or
residuals within each convention is sound. The scripts therefore do not
gate on DC-vs-AC angle agreement; the observation is recorded here.
