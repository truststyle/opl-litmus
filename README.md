# OPL-Litmus

Deterministic precondition litmus tests — a "System 0" layer that checks data, structure, and conservation laws before any solver, optimizer, or AI model runs.

> Tap the water with the paddle before you row.

## What it is

Not a model. No training, no probability — just a combination of plain Python. Before System 2 (LLM reasoning, numerical optimization) or System 1 (fast structured decisions) touches a problem, OPL-Litmus asks the only question that can be answered deterministically:

> **Do the premises of this world hold at all?**

For each scope, the gates are re-derived from scratch — conservation laws, connectivity, sign/unit conventions, date sanity — and anything that cannot be verified is honestly declared unverifiable. What can be checked exactly is checked exhaustively, 100% deterministically.

## Editions in this repository

| Script | Scope | Gates |
|---|---|---|
| `scripts/logistics9_litmus.py` | Logistics network (translated IEEE 9 model) | data integrity, connectivity, N-1 enumeration, capacity, conservation |
| `scripts/pharma_litmus.py` | Pharmaceutical supply chain records (SCMS) | cross-field reconciliation (line value = unit price x qty), date sanity |
| `powerflow/dc_litmus.py` | 4-bus DC power flow | sign conventions, exact rational conservation, sensitivity proof |
| `powerflow/ieee9_litmus.py` | IEEE 9-bus AC (Anderson–Fouad) | data integrity, connectivity, conservation, AC convergence |
| `powerflow/ieee9_n1_litmus.py` | IEEE 9-bus N-1 enumeration | island detection, overload screening across all outages |
| `powerflow/ieee9_n1_stability.py` | IEEE 9-bus N-1 voltage indicators | min voltage / |dV| tracking (indicators, not gates) |
| `powerflow/ieee9_c6_relief.py` | IEEE 9-bus overload relief | redispatch protocol R1–R3 with exact residual check |

Each edition declares its scope honestly: N-1 analysis on transaction records is a category error and is out of scope; conservation is re-derived there as cross-field reconciliation instead.

## Lineage: the power-flow prototype

This tool grew out of precondition checks for power-flow computations (4-bus DC and IEEE 9-bus AC, including N-1, stability and overload-relief gates). The original five power-flow scripts are archived on Zenodo, and also included here in `powerflow/` with their run logs:

Yuji Ishikawa, *OPL-Litmus: precondition litmus tests for power-flow computations (prototype)*, Zenodo (2026). DOI: [10.5281/zenodo.24623587](https://doi.org/10.5281/zenodo.24623587)

The gates in that prototype were re-derived for logistics networks and supply-chain records here — same discipline, different translation.

## Notable result

Running the pharma edition on the public SCMS delivery history (10,324 records of USAID/PEPFAR health-commodity shipments, 2006-2015) surfaced 598 line-value mismatches against the conservation gate — 126 of them substantive, the worst $49.90 — before any forecasting ran. See `examples/pharma-litmus-report-20261130.txt`.

Power-flow results (IEEE 9-bus N-1, all nine outages): 3 islanded FAILs, 2 ALERTs at 107.5%, 4 PASSs; 55 MW redispatch closes both alerts with exact residual zero — see `powerflow/log-ieee9-n1.txt` and `powerflow/log-c6-relief.txt`.

## What it is not

- **Not a universal validator.** Gates are re-derived per scope; that re-derivation is the discipline.
- **Not a substitute for domain expertise.** It only refuses to let you compute on a broken world.

## Citation

```bibtex
@misc{opl_litmus,
  author = {Yuji Ishikawa},
  title  = {OPL-Litmus: precondition litmus tests for power-flow computations (prototype)},
  year   = {2026},
  doi    = {10.5281/zenodo.24623587}
}
```

## License

Code: MIT. Documentation: CC BY 4.0. See [LICENSE](LICENSE).
