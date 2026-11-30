# Ancillary files for "Strict monotonicity of the spin scores in the equally spaced three-angle precession protocol"

These files reproduce every computational step of `../PAPER_spin.tex`. The theorem is the strict form of Zaw–Scarani, npj Quantum Inf. 11, 152 (2025), Eq. (35).

## Run

    # First run from the reduced review archive, whose witness streams are omitted:
    ./run_all.sh --fresh

    # Subsequent replay after the witness streams have been generated:
    ./run_all.sh

The retained JSON checkpoints are not standalone replay certificates. If the witness streams are absent, the first run must use `--fresh`.

Requirements: Python 3.12 with python-flint 0.9.0, numpy 2.5.5, scipy 1.18.1, mpmath 1.3.0 and sympy 1.14.0 (the exact versions used are in `outputs/versions.txt`). Set `PYTHON=/path/to/python` to use another interpreter. All numerics are single-threaded and only one process runs at a time.

## Contents

| Path | Role | Paper |
|---|---|---|
| `scripts/codex_spin_round7.py` | trial-vector proposer (floating point; only produces data) and fixed-point helpers | §6 |
| `scripts/codex_spin_prefix_certificate.py` | resumable generation, storage and **exact integer replay** of the brackets for σ_n, 0≤n≤10000; checks ℓ_n>u_{n+1} | §6, Prop. 1 |
| `run_prefix.sh` | runs the three shards sequentially, then replays and summarizes | §6 |
| `scripts/check_prefix_arb.py` | **independent** replay of all 10,000 comparisons in Arb ball arithmetic (192 bits) from the exact definition of V_j; shares only the trial vectors | §6, Prop. 1 |
| `scripts/check_analytic.py` | 25 exact/symbolic/high-precision checks of Lemmas 1–2, §2.1, identities (3)–(11), the kernel inequalities and the arithmetic of §5; numerical items are labelled NUMERICAL | §§2–5 |
| `scripts/codex_spin_round3.py` | exact folded-Gram entry increases (n≤60) and residue-series enclosures (inherited) | §3 |
| `scripts/codex_spin_round8.py` | exact rational constants of §5, plus outward interval spot checks (one ordered pair of distinct two-block inputs; an outward upper bound for each of the four block differences at n=10000, 10001, 16384) (inherited) | §5 |
| `lean/codex_spin_round9.lean` | Lean 4 + Mathlib lemmas (weighted-average enclosure, similarity transfer, arithmetic of a gap bound not used in the paper). Run this file separately in a Lean project with Mathlib | §6 (Lemma 3) |
| `outputs/prefix/` | brackets (`prefix_*.json`), witness streams (`prefix_*.u64le.gz`, n+1 little-endian uint64 per index, concatenated gzip members) and `prefix_result.json` | §6 |
| `outputs/prefix_result_archived_2026-11-27.json` | totals of the original 27 Nov 2026 run; `run_all.sh` checks the range, counts and denominator and verifies a minimum certified gap at least the published bound | §6 |
| `outputs/*.log`, `outputs/versions.txt` | logs of the release run (30 Nov 2026) | |
| `SHA256SUMS` | SHA-256 of every file in this directory | |

## Results of the release run (30 November 2026, Apple silicon, one core)

- Prefix: 10,001 brackets and 10,000 strict comparisons. The minimum certified score gap is 4023831/200000000000000 at n=9999. In the recorded release environment, the regenerated brackets and witnesses were byte-identical to the 27 Nov 2026 archive. Archived release results are retained for provenance. A fresh run may produce different trial vectors and bracket diagnostics. Acceptance requires exact replay of the full range and a minimum certified gap at least the published bound.
- Arb replay: all 10,000 comparisons verified. The minimum certified score gap is ≥ 2.0119e-8, at n=9999.
- `check_analytic.py`: 25/25 checks passed. `codex_spin_round3.py` and `codex_spin_round8.py` passed.
- Lean: the standalone runner has no project-local Mathlib environment. A separate offline check with Lean 4.36.0 and an existing Mathlib build passed.

## Provenance

The prefix scripts and the inherited checkers come from the working rounds (OpenAI Codex). The only change to them is that the output directory of `codex_spin_prefix_certificate.py` is now set by `SPIN_PREFIX_DIR`, with default `outputs/prefix`. `check_analytic.py`, `check_prefix_arb.py`, `run_all.sh` and `run_prefix.sh` were written for this release with Claude Code.
