# Measured densities of gases (D184, test `gerg_density` of `fs-thermo`)

`gases.csv`: 724 points of six gases from four papers, all points of the papers' tables, **none left out**. `compositions.csv`: mole %, as archived. All from the
NIST/TRC ThermoML Archive (https://trc.nist.gov/ThermoML/, doi 10.18434/mds2-2422, snapshot 2020-09-30), which represents the data of the papers as published.

| Gas | Paper | Method |
|---|---|---|
| RNG: methane + ethane + propane, a synthetic residual natural gas | doi 10.1021/acs.jced.6b00137 (2016), 10.1021/je100500t (2011) | `sinker` 0.05 %; `isochoric` 0.05 to 0.3 % |
| CH4-75, CH4-50, CH4-25: methane + nitrogen | doi 10.1021/acs.jced.6b00138 (2016) | vibrating tube |
| CO2-95, CO2-90: carbon dioxide + nitrogen + argon | doi 10.1021/acs.jced.5b00625 (2015) | single sinker |

The archive has no second natural gas. Five more, of 11 to 13 compounds, were scored for D184 (doi 10.1016/j.ijhydene.2018.10.027 and 10.1016/j.ijhydene.2025.05.173); their
licence (CC BY-NC-ND) does not allow the numbers here, so only the scores are recorded, in D184.

The densities in `../gas-viscosity` (Schley 2004, Langelandsvik 2007) are calculated by their authors, not measured, and are no test of a density.
