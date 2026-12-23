# Environment and Climate Change Canada: crude-oil densities

Contains information licensed under the Open Government Licence - Canada
(https://open.canada.ca/en/open-government-licence-canada). Source: Environment and Climate Change Canada, *Environment
Canada Crude Oil and Petroleum Product Database*, 2021,
https://open.canada.ca/data/en/dataset/53c38f91-35c8-49a6-a437-b311703db8c5, as collected in the NOAA ADIOS oil database
(records with the prefix EC; task D164, 2026-12-22).

- `eccc-density.csv`: measured density of 53 fresh crude oils and bitumen blends at 15 C and at another temperature
  (0 C for 52 of them).
- `eccc-distillation.csv`: their cumulative mass distilled against temperature.

Selection, fixed before any density was predicted: fresh sample, a density at 15 C and at another temperature, density
falling with temperature, at least three rising distillation points, and a mean expansion between 2e-4 and 2e-3 per K.
