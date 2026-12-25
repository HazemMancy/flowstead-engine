# Measured properties of ethylene, diethylene, triethylene and propylene glycol (D180, cases V085 to V093)

Values from the NIST/TRC ThermoML Archive (https://trc.nist.gov/ThermoML/, doi 10.18434/mds2-2422), which represents the data of the papers as published; the DOI of each paper is in the last column. Other sources:

- Vapour pressure of triethylene glycol below 1 kPa: Krieger et al. 2018 (doi 10.5194/amt-11-49-2018, CC BY; data doi 10.3929/ethz-b-000168628), without the points its authors give 35 to 70 % uncertainty.
  Its boiling point, Steele et al. 2002, as quoted by Gironi et al.; heats of vaporisation of the same paper as listed by the NIST WebBook (SRD 69). The original was not seen.
- Water activity: Marcolli and Peter 2005 (doi 10.5194/acp-5-1545-2005), Table 3, transcribed from the page image; Weng et al. 2011 (doi 10.1016/j.tca.2010.10.012), freezing points turned into activities with the heat of fusion
  of ice (6010 J/mol, change of heat capacity 38.1 J/(mol K)). Infinite dilution in triethylene glycol: Parrish et al. 1986 and Bestani and Shing 1989, **read from the vector markers of a figure of Gironi et al.**, not from the papers.
- `dried-gas.csv`: Qvistgaard et al. 2023 (doi 10.1016/j.fluid.2022.113660, **CC BY 4.0**), Table 7, transcribed from the page image twice, independently, without a difference. Triethylene glycol in the gas at 60 bar scatters by a factor above 100 between repeats: not used.
- `dried-methane-ethane.csv`: Trancoso Fernandes dos Santos, thesis, Technical University of Denmark 2024, Table 19, typed twice from the page image, without a difference: water in methane and ethane over triethylene glycol + water. **Held back from every fit (D185)**; the thesis itself is not stored.
- Water activity over triethylene glycol at 298 and 333 K: `../water-pairs/herskowitz1984_teg_water_isopiestic.csv`.

Larger sets are thinned to evenly spaced points, chosen without looking at the error; the head of each file says how many. **The k_ij were fitted to part of these points** (Horstmann 2004, Chouireb 2018 at 50 kPa for diethylene glycol,
for triethylene glycol six sources: `dried-gas.csv`, Herskowitz, Parrish, Bestani, Chouireb, Aniya above 30 mol % water; Fendu and Oprea 2014, most of `gas-solubility.csv`), and the viscosities are part of the regression of D179: there the cases are regression checks. The scores on data the fits had not seen are in DECISIONS D180.
Not used: Mostafazadeh et al. 2009 (triethylene glycol + water) contradicts five other sources; Aniya et al. 2015 below 30 mol % water contradicts Parrish and Bestani (listed, not scored); Jia et al. 2018 (ethylene glycol) contradicts
Marcolli and Peter.
