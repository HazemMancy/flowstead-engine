# Measured liquid viscosities: solvents, their solutions, loaded amine (D179, cases V081 to V083)

Values from the NIST/TRC ThermoML Archive (https://trc.nist.gov/ThermoML/, doi 10.18434/mds2-2422), which represents the data of the papers as published, and from two open
papers (CC BY 4.0) transcribed from their page images: Karunarathne, Eimer and Oi 2020, Fluids 5, 13 (doi 10.3390/fluids5010013, Tables 7 and 9) and Appl. Sci. 10, 3196
(doi 10.3390/app10093196, Table A5).

Each file holds an evenly spaced part of the points the method was scored on (sorted by temperature and composition, the middle of equal parts, chosen without looking at
the error). **They are part of the points the constants were fitted to, so these cases are regression checks, not independent tests.** The scores on papers the fit had not
seen are in DECISIONS D179. Three papers left out of the fit (D179) are not here: 10.1021/je0340755 (propylene glycol), 10.1016/j.fluid.2014.11.009 and 10.1021/je300628e
(methyl diethanolamine).

- `water.csv`: 240 points, five solvents with water and pure, some to 420 bar, and pure sulfolane. A pressure of 101325 Pa stands where the paper says atmospheric or none.
- `loaded.csv`: 40 points of aqueous monoethanolamine with carbon dioxide.
- `blends.csv`: 40 points of two solvents with at least 10 mass % water; nothing was fitted to these.

The DOI of the paper stands in every row.
