# Files taken from HazemMancy/Flowstead

Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

Copied on 2026-11-13 from `HazemMancy/Flowstead` at commit `425c1830df7b58c65cc7eaadf03f323720f2fccf`, with the
owner's written permission as sole author (docs/DECISIONS.md D15). Their GPL headers were replaced by the header
above on his instruction.

| Here | From | Used for |
|---|---|---|
| `contracts/*.cs` | `engine/src/Flowstead.Engine.Contracts/` | the wire contract, as the specification for `fs-api::contract` |
| `shared/openapi.yaml`, `shared/schema/` | `shared/` | HTTP routes and the flowsheet JSON schema |
| `shared/fixtures/*.json` | `shared/fixtures/` | recorded requests and results, for serde round-trip tests |
| `shared/units/test-vectors.json` | `shared/units/` | unit-conversion test vectors (VALIDATION V001) |
| `benchmarks/NN-*/input.json`, `expected.json` | `benchmarks/` | benchmark flowsheets; the recorded results are black-box numbers from the old DWSIM-based engine |

Not copied, on purpose: anything that is DWSIM's or exported from it (`case.dwxmz` files, `with-script.dwxmz`,
`shared/compounds/catalogue.json`, `engine/patches`, the worker source), the benchmark tools that drive the old
engine, and the numeric pipe-fitting table inside `contracts/Model.cs` (ids kept, numbers removed).

Comments in these files still describe the old engine ("DWSIM's ..."). They are kept as written; where this engine
behaves differently the difference is recorded in `docs/ARCHITECTURE.md` section 6.
