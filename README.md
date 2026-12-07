# Flowstead Engine
Developed by Hazem ElMancy
Process-simulation engine for Flowstead, written from scratch in Rust from published science.

Licensed under the Apache License, Version 2.0: see `LICENSE` and `NOTICE`. Third-party data keep their own licences:
see `THIRD_PARTY_NOTICES.md` and `docs/DATA_SOURCES.md`.

## Where to start

0. `docs/SESSION_START.md`: the prompt that starts a new session.
1. `docs/STATUS.md`: what is done, what fails, the next task.
2. `docs/ARCHITECTURE.md`: crates, APIs, error model, determinism rules, targets.
3. `docs/THERMO-DESIGN.md`: every equation and algorithm with its source.
4. `docs/VALIDATION.md`: validation cases and the harness.
5. `docs/DATA_SOURCES.md`: where every constant comes from and under which licence.
6. `docs/DECISIONS.md`: decisions, reasons and checks.
7. `docs/HYSYS_REQUESTS.md`: HYSYS values requested from the owner.
8. `reference/flowstead/`: the wire contract, unit vectors and benchmarks taken from Flowstead.

## Rules

- Clean room: no code from DWSIM or any GPL / LGPL project is copied or translated (`docs/DECISIONS.md` D1, D17).
- HYSYS is the benchmark. No value from a paid standard enters the repository (D21).
- Never report a number the engine did not calculate.
- Every engineering result is tested against an independent reference.
- Same input, same numbers, on every platform.
