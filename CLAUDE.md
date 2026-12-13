# Project Rules: AICA-Net (ACM-BCB 2027)

1. Read `EXECUTION_PLAN.md` and `SPEC.md` before writing code. Whenever they conflict, `EXECUTION_PLAN.md` overrides `SPEC.md` (specifically Fixes F1–F4 and Novelty Upgrades N1–N4).
2. Work strictly one Phase at a time. Never proceed past a Phase Gate if an assertion fails.
3. Never fabricate, hardcode, or simulate experimental metrics. Synthetic data is only permitted inside `tests/` for unit testing.
4. Keep test labels sealed behind `--unblind` until `configs/frozen.yaml` is committed and tagged `frozen-v1`.
5. Keep all scripts reproducible on Windows / WSL2 and log exact file hashes in `data/raw/MANIFEST.json`.