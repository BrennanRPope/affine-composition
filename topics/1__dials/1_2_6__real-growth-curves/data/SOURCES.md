# Data for 1.2.6: where each file comes from

All three files are small copies of public data, kept here so the checks run without a network.

## population.csv

World population, one row per year, with a `source` column.

- `UN2015`: the UN's rounded estimates for 1750, 1800, 1850, 1900 and 1950, the "UN (2015)" column of Wikipedia's
  "Estimates of historical world population" tables, as already used on page 1.2.5 (read Dec 1, 2026). These are
  estimates, not counts.
- `WB`: the World Bank's World Development Indicators series SP.POP.TOTL ("Population, total"), row "World", 1960 to
  2025, from the copy in the Frictionless Data repository github.com/datasets/population (file
  `data/population.csv`, read Dec 1, 2026). World Bank data are CC BY 4.0. The World Bank builds this series from the
  UN's World Population Prospects.

The two sources agree where they meet: 3.026 billion (UN, 1960) against 3.022 billion (World Bank, 1960).

## transistors.csv and frequency.csv

Karl Rupp's "Microprocessor Trend Data", folder `50yrs`, files `transistors.dat` (transistors per chip, stored there
in thousands; multiplied by 1000 here) and `frequency.dat` (typical clock frequency in MHz), from
github.com/karlrupp/microprocessor-trend-data (read Dec 1, 2026). CC BY 4.0. The rows up to 2010 were collected by
M. Horowitz, F. Labonte, O. Shacham, K. Olukotun, L. Hammond and C. Batten, and the rows from 2010 by K. Rupp. Each
row is one chip, so a year can have several rows; `realgrowth.chips()` keeps the best chip so far at each year.
