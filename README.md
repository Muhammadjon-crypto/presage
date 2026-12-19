# PRESAGE

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25432866.svg)](https://doi.org/10.5281/zenodo.25432866)

**Predicting RESistance from AGricultural Exposure.**

Agricultural azole fungicides and clinical triazole antifungals attack the same
enzyme. Spraying crops has already produced *Aspergillus fumigatus* resistant to
drugs the patient never took. The same setup is now forming around the next
class: olorofim is a clinical DHODH inhibitor in trials, and ipflufenoquin is an
agricultural DHODH fungicide already approved and in use.

This repository holds a model that asks whether that repeat is avoidable, and —
more usefully — how much of its own answer is actually supported by the data.

## What is here

```
src/        the model, C++17, 24 genotypes over two patches
config/     parameters, MIC matrix, deployment schedules, calibration targets
analysis/   calibration, the cross-country test, profiles, ensemble, figures
results/    fitted parameters and saved outputs
paper/      the manuscript and its figures
```

## Build and run

```
make                             # builds ./afp
python analysis/fit.py joint     # calibrate on both countries
python analysis/denmark.py       # frozen transfer + intensity scan
python analysis/profiles.py      # profile likelihood, Hill fixed vs free
python analysis/ensemble.py      # MCMC ensemble + forecast
python analysis/figures.py       # redraw figures
```

Needs a C++17 compiler, Python 3.8+, numpy, scipy and matplotlib. The Python
shells out to the binary rather than reimplementing the dynamics, so the
analysis and the paper cannot drift apart.

The binary reads `config/deployment.csv` relative to its working directory, so
running a second country means a second directory. `common.danish_workdir()`
builds one.

## The main results

With no agricultural DHODH deployment, no parameter set consistent with both
countries puts clinical DHODH resistance above 5% this century (0 of 60).
Aggressive deployment crosses in all 60, median 2045. Slow deployment crosses
in 35 of 60, but late, median 2086.

Two results cut against the model and are reported as such. A three-parameter
logistic curve fits the Dutch trajectory slightly better than the mechanism
does, so that trajectory is a consistency check and not evidence. On a temporal
holdout the model undershoots both unseen periods by about a quarter.

The result we think travels furthest is about method rather than fungi. Profile
likelihood is normally run by fixing one fitted parameter and re-optimising the
others, while structural constants chosen by hand stay fixed. Doing that here
made the migration rate look measurable. Allowing one hand-set constant (the
Hill coefficient) to be re-optimised at each point flattens the profile across
the whole scanned range, which by our own stated criterion means the data
contain no information about it. Three measurable parameters became two, and
nothing inside the original analysis signalled the problem.

## Known to be wrong

- The post-2011 plateau in the Dutch data is not reproduced, and we do not know
  why. Adding a non-cyp51A resistance state was our hypothesis for it; it fixed
  the allele composition and did not fix the plateau.
- The model diverges sharply after the calibration window ends: 20.6% by 2020
  against 9.5% observed in 2016.
- Agricultural MIC values for TR46, G54 and the non-cyp51A state are estimates,
  not measurements. They carry `est` in the provenance column of
  `config/mic_matrix.csv`.
- The TR34 mutation rate sits at the bottom of its search box in the six-state
  fit.
- Denmark's TR34 share is underpredicted: 0.448 against 0.59.
- The sprayed reservoir fraction is assumed transferable between countries. The
  documented Dutch hotspot is flower-bulb waste; Denmark is cereals. If the
  reservoir structure genuinely differs, that assumption is doing work it has
  not earned.

## Data sources

Dutch surveillance from Buil et al. 2019. Danish surveillance from Risum et al.
2022 and Astvad et al. 2026. Danish per-substance fungicide sales from the
Danish Environmental Protection Agency's TRIAFUNG report (2023). Conazole sales
per country from Eurostat `aei_fm_salpest09`, category F04_01. Full references
are in the manuscript.

## Citation

Archived at Zenodo: [10.5281/zenodo.25432866](https://doi.org/10.5281/zenodo.25432866).
See `CITATION.cff` for the full entry.
