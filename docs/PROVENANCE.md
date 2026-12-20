# Provenance of translated code and bundled data

fastmatchit is distributed under the GNU General Public License: the author's code under
version 3 or later and the files translated from Matching under version 3 only (see "Terms of
the translated GPL-3 material" below). Several modules translate algorithms and behavior from R packages, and the
test suite bundles datasets from R packages. This file lists each source, its license and
what fastmatchit takes from it. All sources below are free software whose licenses permit
redistribution under version 3 of the GPL.

## Translated code

| fastmatchit module | Source (version consulted) | Source license | What is translated |
|---|---|---|---|
| `_api.py`, `_nearest.py`, `_nn_kernels.py`, `_subclass.py`, `_exactcem.py`, `_cardinality.py`, `_summary.py`, `_matchdata.py`, `_weights.py`, `_distance.py`, `_mahdist.py`, `_plot.py` | MatchIt 4.8.2 (Greifer, Ho, Imai, King, Stuart) | GPL (>= 2) | User interface, argument checks, greedy matching rules and tie conventions, weights, subclassification, CEM, cardinality constraints, balance statistics, plots |
| `_optimal.py` (`fullmatch`, `full_match_flow`) | optmatch 0.10.8 (Hansen, Fredrickson, Errickson, Buckner, Rauh) | MIT ("YEAR: 2022, COPYRIGHT HOLDER: optmatch authors") | The min-cost flow network of `fullmatch()` and its recovery step for `max.controls`; the solver itself is new (sparse graph, LP duality certificate, HiGHS) |
| `_quick.py` | quickmatch 0.2.3 and scclust 0.2.5 (Savje, Higgins, Sekhon) | GPL (>= 3) | Generalized full matching: nearest-neighbor digraph, seed selection by in-degree ("inwards updating"), assignment of remaining units |
| `_genetic.py` | Matching 4.10-15 (Sekhon, Saarinen), GenMatch | GPL-3 | Genetic search over covariate weights and its fitness function |
| `_glm.py` | R `stats::glm.fit` | GPL (>= 2) | Starting values, IRLS iteration, convergence rule and warnings |

The optmatch license (MIT) requires that its notice be kept with substantial portions of the
software:

    MIT License. YEAR: 2022. COPYRIGHT HOLDER: optmatch authors.
    Permission is hereby granted, free of charge, to any person obtaining a copy of this
    software and associated documentation files (the "Software"), to deal in the Software
    without restriction, including without limitation the rights to use, copy, modify, merge,
    publish, distribute, sublicense, and/or sell copies of the Software, and to permit persons
    to whom the Software is furnished to do so, subject to the following conditions: The above
    copyright notice and this permission notice shall be included in all copies or substantial
    portions of the Software. THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND,
    EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY, FITNESS
    FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT
    HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF
    CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE
    USE OR OTHER DEALINGS IN THE SOFTWARE.

Versions 0.1.0 to 0.1.5 declared GPL-2.0-or-later. Because `_quick.py` and `_genetic.py`
translate GPL-3 code, version 0.1.6 corrected the license.

### Terms of the translated GPL-3 material

The license fields of the R sources differ in whether later versions of the GPL may be used:

* quickmatch and scclust declare "GPL (>= 3)", which permits version 3 or any later version.
  `_quick.py` is therefore offered under GPL-3.0-or-later.
* Matching declares "GPL-3", which in R's license database means version 3 only, without the
  later-version option. `_genetic.py`, which translates the genetic search and fitness function
  of `GenMatch`, and the two test datasets taken from Matching (`lalonde_dw.csv`, `ggi.csv`) are
  therefore distributed under GPL-3.0-only. These files carry an SPDX line saying so.
* MatchIt and R's `stats` declare "GPL (>= 2)", compatible with either choice.
* optmatch is MIT licensed; its notice is reproduced above.

The author's own code is offered under GPL-3.0-or-later. Because the distribution contains
GPL-3.0-only files, the package as a whole can be redistributed under version 3 of the GPL;
the package metadata states the license expression `GPL-3.0-or-later AND GPL-3.0-only`
accordingly, and the Zenodo deposits record GPL-3.0-only for the combined work with these
component terms in their notes. This section records provenance and the terms the sources declare; it is not a
legal opinion.

## Bundled data

| File | Source | Source license | Notes |
|---|---|---|---|
| `src/fastmatchit/data/lalonde.csv` | MatchIt 4.8.2, `lalonde` | GPL (>= 2) | Dehejia and Wahba (1999) subsample of LaLonde (1986): 185 NSW treated men and 429 comparison men from the PSID |
| `tests/fixtures/data/lalonde.csv` | MatchIt 4.8.2, `lalonde` | GPL (>= 2) | As above, with a simulated sampling weight `sw` |
| `tests/fixtures/data/lalonde_dw.csv` | Matching 4.10-15, `lalonde` | GPL-3 | The experimental NSW sample (185 treated, 260 controls) |
| `tests/fixtures/data/ggi.csv` | Matching 4.10-15, `GerberGreenImai` | GPL-3 | Gerber and Green (2000) get-out-the-vote data, selected columns |
| `tests/fixtures/data/nuclearplants.csv` | optmatch 0.10.8, `nuclearplants` | MIT | Cox and Snell (1981) nuclear plant data |
| `tests/fixtures/data/sim.csv` | simulated by `tests/validation/make_reference.py` | GPL-3.0-or-later | |
| `tests/fixtures/r_validation.json.gz`, `tests/fixtures/effect_reference.json` | output of R MatchIt, optmatch, sandwich, marginaleffects on the data above | as the data | Generated by the scripts in `tests/` |

`tests/validation/make_reference.py` rebuilds the R reference results; the datasets are
exported from the installed R packages by the same script.
