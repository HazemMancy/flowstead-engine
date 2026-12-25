# Measured bubble points of hydrogen binaries (D230)

The nine K_ij of hydrogen fitted for the Lee-Kesler-Plocker model, and the errors quoted for the pairs that stay as printed, rest on 538 points of 13 binaries.
Not a score set: the errors the engine quotes for the fitted pairs come from cross-validation inside it.

**In this folder:** `hydrogen-archive.csv`, 131 points of 5 binaries (methane, benzene, toluene, cyclohexane, methylcyclohexane) from the NIST/TRC ThermoML Archive
(doi 10.18434/mds2-2422), all with 0.001 or more hydrogen. The test `fitted_pairs` of `fs-thermo` runs on them.

**Not in this folder: the other 407 points, of 11 binaries.** Their two sources give no licence to reproduce them (ruling of the M5 coordinator), so here are only
the references. The numbers were read from page images and typed twice; the script comparison found no difference.

- C.L. Young (ed.), *Hydrogen and Deuterium*, IUPAC Solubility Data Series vol. 5/6, Pergamon 1981 (copyright IUPAC, all rights reserved), offered for reading by NIST,
  https://srdata.nist.gov/solubility/IUPAC/SDS-5-6/SDS-5-6.pdf. Pages as printed:

| Hydrogen with | Original paper | Pages | Points |
|---|---|---|---|
| methane | 10.1080/00986448008912543 | 329, 330 | 35 |
| ethane | 10.1021/ie50540a033 (K-values of both, from which x follows); 10.1252/jcej.5.339 | 333, 334; 338 | 22; 16 |
| propane | 10.1002/aic.690170119 | 344, 345 | 45 |
| n-butane | 10.1002/aic.690210614; 10.1021/ie50493a050 | 352, 353; 349, 350 | 24; 23 |
| n-hexane | 10.1002/aic.690030223 | 361 to 363 | 28 |
| n-heptane | 10.1524/zpch.1960.24.1_2.103 | 364 | 12 |
| cyclohexane | 10.1021/je60028a006 | 388 | 16 |
| benzene | 10.1063/1.1732399; 10.1002/aic.690110318 | 412; 413 | 36; 10 |
| nitrogen | 10.1016/0021-9614(78)90083-6; 10.1002/aic.690070306 | 599, 600; 596 | 22; 7 |
| carbon monoxide | 10.1016/0378-3812(81)85008-x ("in press" there) | 607, 608 | 29 |
| carbon dioxide | 10.1016/0009-2509(81)80085-1 ("in press" there); 10.1021/je60037a007 | 617, 618; 614, 615 | 31; 20 |

- Carbon dioxide also from 10.1016/j.ijggc.2015.02.018, Table 5 of the authors' version (https://archimer.ifremer.fr/doc/00692/80388/): 31 points.

Rows were chosen before any score: every isotherm, 0.005 or more hydrogen in the liquid, up to about 14 MPa, the rows nearest to 2, 3.5, 7, 10 and 14 MPa.
Left out, and why: ethylene (its one paper with liquid compositions has no DOI), n-pentane (only a curve at 298 K), hydrogen with n-decane and
heavier (the model refuses these pairs), two rows of n-butane at 327.65 K whose printed total pressure is below hydrogen's partial pressure.

**A warning to others: densities of hydrogen + carbon monoxide in the archive.** The record of 10.1021/je700307r for this pair (48 points, 308 to 343 K, 8.8 to 23.1 MPa, 5 to
11 mole % hydrogen) gives 472 kg/m3 at 308 K and 8.8 MPa, where an ideal gas has 92; over the 48 points the densities are about four times those of this model and of
Peng-Robinson. They look like those of a fluid rich in carbon dioxide, which the same paper also measures; which entry of the record is wrong we cannot tell without the paper. Not used anywhere. Its
record for hydrogen + carbon dioxide agrees with the models within 1 % on average.

Rows were chosen before any score: every isotherm, 0.005 or more hydrogen in the liquid, up to about 14 MPa, the rows nearest to 2, 3.5, 7, 10 and 14 MPa.
Left out, and why: ethylene (its one paper with liquid compositions has no DOI), n-pentane (only a curve at 298 K), hydrogen with n-decane and
heavier (the model refuses these pairs), two rows of n-butane at 327.65 K whose printed total pressure is below hydrogen's partial pressure.
