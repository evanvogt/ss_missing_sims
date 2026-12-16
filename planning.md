# Simulations for the sample size and missing data paper

Use this doc to plan out all the simulations required to finish the sample size and missing data work for the paper, and work out what can be reused from old studies.

## general thoughts (16/12/2026)
- I think that the sample size folder is almost redundant since a complete data version is run inside the missing folder.
- the only thing that is missing in the missing folder is the confidence interval generation, need to add this to the missing simulations.
    - this also means adding back in the stuff about multiple imputation and bootstrap from the orginal simulations folder.
- performance evaluation has so far been just within the same dataset that was used to fit the models, but it would also be good to evaluate perfomance on a grid of test points.
- When this folder started I removed the adaptive subsampling ratio for confidence intervals, but I think that this should be added back in again, at least for the complete data scenario, so I can work on how to improve it.