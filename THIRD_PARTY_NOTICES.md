# Third-party notices

Data and tools from these sources are used in this repository. Each keeps its own licence.

## NASA CEA thermodynamic database

`data/components.csv` contains values derived from `data/thermo.inp` of NASA CEA (https://github.com/nasa/cea):

> CEA – Chemical Equilibrium with Applications
> Copyright (c) 2025, United States Government as represented by the Administrator of the National Aeronautics
> and Space Administration. Licensed under the Apache License, Version 2.0.
> Data: NASA CEA thermodynamic and transport databases; source: NASA TP-2002-211556.

Apache License 2.0: https://www.apache.org/licenses/LICENSE-2.0

## CoolProp

Values in `data/components.csv` and reference values in `validation/` were computed with CoolProp
(http://www.coolprop.org), MIT licence. Bell, I. H., Wronski, J., Quoilin, S., Lemort, V. Pure and pseudo-pure
fluid thermophysical property evaluation and the open-source thermophysical property library CoolProp. Ind. Eng.
Chem. Res. 53 (2014) 2498-2508. The MIT licence text is reproduced here when the first CoolProp-derived value ships
in a product release.

## libm, serde, serde_json, toml

Rust crates used by the engine: libm (MIT), serde, serde_json, toml (MIT OR Apache-2.0).
