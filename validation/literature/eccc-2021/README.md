# Environment and Climate Change Canada, Crude Oil and Petroleum Product Database, 2021

Contains information licensed under the Open Government Licence - Canada
(https://open.canada.ca/en/open-government-licence-canada). Dataset:
https://open.canada.ca/data/en/dataset/53c38f91-35c8-49a6-a437-b311703db8c5

Eight crudes, fresh samples: density at 15 C, dynamic viscosity at 15 C and the distillation curve by mass. The values were taken from the
records with prefix EC in NOAA's ADIOS oil database (commit 37303bd), which reproduce this dataset; nothing else of that database is kept
here. Chosen by `validation/reference/v073_adios_scoring.py subset`: the first eight by record number that meet the rules of D162 and
whose distillation method includes the residue (not ASTM D2887), whatever their score.
