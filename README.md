# Flowstead Engine

Process-simulation engine for Flowstead, written from scratch in Rust from published science.

Proprietary. Copyright (c) 2026 Hazem ElMancy. All rights reserved. No licence is granted to use, copy, modify or
distribute this software.

## Where to start

1. `docs/STATUS.md`: what is done, what fails, the next task.
2. `docs/ARCHITECTURE.md`: crates, APIs, error model, determinism rules, targets.
3. `docs/THERMO-DESIGN.md`: every equation and algorithm with its source.
4. `docs/VALIDATION.md`: validation cases and the harness.
5. `docs/DATA_SOURCES.md`: where every constant comes from and under which licence.
6. `docs/DECISIONS.md`: decisions, reasons and checks.

## Rules

- Clean room: no code from DWSIM or any GPL / LGPL project, read or copied (`docs/DECISIONS.md` D1).
- Never report a number the engine did not calculate.
- Every engineering result is tested against an independent reference.
- Same input, same numbers, on every platform.
