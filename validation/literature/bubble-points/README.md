# Measured bubble points of binaries (D183, tests of `fs-thermo`)

`thermoml-binaries.csv`: 491 points of 41 binaries from 57 papers of 2003 to 2020, none of which Plocker, Knapp and Prausnitz (1978) could have used for
their K_ij. Values from the NIST/TRC ThermoML Archive (https://trc.nist.gov/ThermoML/, doi 10.18434/mds2-2422, snapshot 2020-09-30), which represents the
data of the papers as published. The DOI of the paper stands in every row.

The rule, written before any score:

- pairs of their Table I with both compounds in the engine's database; pressure measured at a given temperature and **liquid** composition;
- mole fraction 0.02 to 0.98, pairs with at least 10 points, all papers, **none left out**;
- at most 12 points of a pair: sorted by temperature and composition, the middle of equal parts, chosen without looking at any error.

Two papers disagree with both models by the same large amount (10.1016/j.fluid.2006.05.014 at 393 K, 10.1016/j.fluid.2017.10.023); they are in all scores.
**One correction** (D183): the seven points of carbon dioxide + methane of 10.1016/j.fluid.2013.11.009. The archive's record gives 0.026 and 0.0527 as the
mole fraction of carbon dioxide; they are methane's, and this file has 1 minus the archive's value. A liquid of 97 % methane does not exist at 278 to 302 K
(methane's critical temperature is 190.6 K); the paper measures impurities **in** carbon dioxide, and its records for nitrogen, oxygen and argon give the
same two shares as the impurity's; with methane's share the pressures lie within 2 % of an ideal mixture's.

`x1` is the mole fraction of compound 1 in the liquid.

`added-pairs.csv`: 138 points of 12 binaries from 15 papers, for the K_ij that are not in Table I: carbon dioxide with hydrocarbons by Figure 12, hydrogen
sulfide with hydrocarbons by carbon dioxide's value. The same selection, but pairs from 5 points on. The archive has no points in the range of the figures for
nitrogen (its heavier pairs lie past the end of Figure 11) and too few for hydrogen.

`training.csv` (D230): 267 points, the training data of the seven K_ij fitted by the engine without hydrogen. From the same archive; **none is in the two score
sets above**, on which no value was fitted. From other papers than the score set's where the archive has them; for benzene with methane and with cyclohexane,
carbon dioxide + cyclohexane and hydrogen sulfide + n-heptane they are the points of the score set's own papers that the selection above left unused (benzene + cyclohexane
has one point more, of another paper). Points measured at a given pressure are included. Liquid mole fraction 0.02 to 0.98.
