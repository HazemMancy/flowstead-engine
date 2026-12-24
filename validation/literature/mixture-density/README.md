# Measured densities of defined mixtures (D167, case V075)

`subset.csv`: 69 points, 62 of them of the 7886 mixture points the method was chosen on, spread evenly over temperature within each
system (pressure in Pa, mole fractions in the order of the system's name). The whole set is not stored: its
sources are listed here and its results are in DECISIONS D167.

Values from the NIST/TRC ThermoML Archive (https://trc.nist.gov/ThermoML/, doi 10.18434/mds2-2422), which represents the
data of the papers as published:

| DOI | Paper |
|---|---|
| 10.1016/j.fluid.2016.08.004 | Regueira, Pantelide, Yan, Stenby 2016, Fluid Phase Equilib. 428, 48: methane + n-decane |
| 10.1007/s10765-020-02694-9 | Bazile, Nasri, Hoang, Galliero, Daridon 2020, Int. J. Thermophys. 41, 115: methane + n-heptane |
| 10.1021/acs.jced.6b00750 | Viscosities and densities of n-hexadecane with dissolved methane or carbon dioxide, J. Chem. Eng. Data (Mohammed, Ciotta, Trusler 2017) |
| 10.1021/acs.jced.6b00131 | Karimi, Hughes, Richter, May 2016, J. Chem. Eng. Data 61, 2782: methane + propane |
| 10.1021/acs.jced.7b00803 | Density and compressibility of multicomponent n-alkane mixtures to 463 K and 140 MPa, J. Chem. Eng. Data |
| 10.1021/je050020m | Zuniga-Moreno, Galicia-Luna, Camacho-Camacho 2005, J. Chem. Eng. Data 50, 1030: CO2 + n-decane |
| 10.1021/je034087q | Chen et al. 2003, J. Chem. Eng. Data 48, 1544: CO2 + n-pentane |
| 10.1016/j.jct.2014.12.015 | Bamgbade et al. 2015, J. Chem. Thermodyn. 84, 108: propane + n-decane, + n-eicosane |
| 10.1016/j.jct.2007.06.014 | Miyamoto, Uematsu 2008, J. Chem. Thermodyn. 40, 240: propane + n-butane |
| 10.1021/je100851w | Jarne, Rivollet, Richon 2011, J. Chem. Eng. Data 56, 84: hydrogen sulfide + propane |

D178 replaced seven points of an unpublished thesis (F. Saryazdi, University of Calgary, 2012; ethane and propane with n-decane), of which only statistics may be
kept, by published ones: three of propane + n-decane, the nearest in composition, temperature and pressure of 10.1016/j.jct.2014.12.015, and four of saturated liquid
ethane + n-tetradecane, evenly spaced over the 21 of 10.1021/je200575c (Kariznovi, Nourozieh, Abedi 2011, J. Chem. Eng. Data 56, 3669), since no ethane + n-decane set is in the
archive. They were chosen without looking at the engine's error. One propane point is 7.1 % off (444.3 K, 146 bar); the lock of that system widened from 2.8 to 5.3 %.

`saturated-methane-n-decane.csv`: 17 densities of the liquid at its bubble pressure, derived and not measured directly (the M5 coordinator,
2026-12-23): the isotherms of 10.1016/j.fluid.2016.08.004 extended from their lowest five pressures to the bubble pressure of the same paper
(1/rho quadratic in ln(P + B); the spread is half the range over B = 5, 20 and 60 MPa). The gap extended over is 39 to 189 bar. Bubble pressures at
0.4520 and 0.7085 methane are interpolated linearly between the compositions measured. A second extrapolation (another form, from the raw file)
gives the same densities within 0.5 kg/m3 at 0.6017.

## Components without COSTALD constants (D169 part 2)

`subset-without-constants.csv`: 60 of 2,966 measured points of ten mixtures with ethanol, methanol, monoethanolamine, methyl diethanolamine or
propylene glycol, spread evenly over composition, and six points each of hydrogen and helium from their reference equations (CoolProp 8.0.0). From the ThermoML Archive:

| DOI | Paper |
|---|---|
| 10.1016/j.fluid.2004.11.019 | Pecar, Dolecek 2005, Fluid Phase Equilib. 230, 36: ethanol + water |
| 10.1021/je049691v | Coquelet, Valtz, Richon 2005, J. Chem. Eng. Data 50, 412: methanol + water, + monoethanolamine |
| 10.1021/je2010038 | Han, Jin, Eimer, Melaaen 2012, J. Chem. Eng. Data 57, 1095: monoethanolamine + water |
| 10.1021/je800416y | Muhammad, Mutalib, Murugesan, Shafeeq 2008, J. Chem. Eng. Data 53, 2217: methyl diethanolamine + water |
| 10.1016/j.jct.2008.07.005 | Romero, Paez, Perez 2008, J. Chem. Thermodyn. 40, 1645: propylene glycol + water |
| 10.1021/je050261u | Watson, Zeberg-Mikkelsen, Baylaucq, Boned 2006, J. Chem. Eng. Data 51, 112: ethanol + n-heptane |
| 10.1016/j.fluid.2005.05.023 | Zeberg-Mikkelsen, Lugo, Garcia, Fernandez 2005, Fluid Phase Equilib. 235, 139: ethanol + toluene |
| 10.1016/j.jct.2005.03.016 | Zeberg-Mikkelsen, Lugo, Fernandez 2005, J. Chem. Thermodyn. 37, 1294: ethanol + methylcyclohexane |
| 10.1016/j.jct.2004.12.010 | Peleteiro et al. 2005, J. Chem. Thermodyn. 37, 935: ethanol + n-decane |
