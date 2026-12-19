# What this model can and cannot measure

Every parameter profiled the same way: fix it on a grid, re-optimise the other
five with differential evolution, keep the interval where dScore <= 2. A profile
that runs to the edge of its scanned range is not an interval, it is an absence
of information, and the parameter is not reported.

## Constrained, reportable

| parameter | best | interval | width |
|---|---|---|---|
| TR34/L98H relative fitness | 0.980 | 0.950 to 1.000 | closed both sides |
| sprayed share of reservoir | 0.005 | 0.0025 to 0.020 | 0.90 log units |
| inter-patch migration per generation | 0.25 | 0.089 to 0.355 | 0.60 log units |

## Not constrained, not reported

| parameter | interval width | runs to edge |
|---|---|---|
| TR46/Y121F/T289A mutation rate | 4.5 log units | yes |
| G54 mutation rate | 6.5 log units | yes |
| M172V mutation rate | 6.5 log units | yes |

TR46 is the surprising one. Its count appears directly in the objective, six of
109 resistant patients, so it ought to pin the rate. It does not. An allele's
observed frequency is its mutation rate multiplied by its selection history, and
the two trade off against each other freely, so counting the allele constrains
the product and leaves the rate open. The same logic explains the other two.

Three of six parameters are measurable from this data. Any mutation-rate number
produced by a single fit of this model is whatever the optimiser landed on, and
earlier drafts of this project reported three such numbers before they were
profiled. They were withdrawn.

## Note on surface roughness

The G54 profile shows an isolated spike of 2.15 at log10 = -0.5 inside an
otherwise flat region. That is optimiser jitter on a flat surface rather than
structure. It is another reason not to read anything into these three.
