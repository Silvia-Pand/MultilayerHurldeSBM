This repository contains the R functions used for the paper
"MULTILAYER DYNAMIC STOCHASTIC BLOCK MODELS FOR
ANALYZING INTERNATIONAL ARMS TRADE PATTERNS" by

- R. Barone (Università Cattolica del Sacro Cuore, IT)
- F. Bartolucci (University of Perugia, IT)
- A. Farcomeni (University of Rome "Tor Vergata", IT)
- S. Pandolfi (University of Perugia, IT)  

In particular it contains the following files:

1. `est_HurdleBvPoisSN_Dyn_multi_MISS.R`: performs variational inference for the Multilayer Dynamic Hurdle SBM model under the MAR assumption
2. `updHurdleBvPoisSN_MISS.R`: internal function to update parameters of the Hurlde Bivariate Poisson distribution 
3. `JHurdleBvPoisSN1_MISS.R`, `JHurdleBvPoisSN2_MISS.R`: internal functions that evaluate the target function to be maximized with respect to the parameters of the Hurdle Poisson components, using a quasi-Newton maximizer
4. `dJHurdleBvPoisSN1_MISS.R`, `dJHurdleBvPoisSN2_MISS.R`: internal functions for evaluating the score vector, that is, the vector of derivatives of the target function with respect the parameters at issue
5. `draw_HurdleSBM.R`: function to simulate the proposed multilayer Dynamic Hurdle SBM
6. `Simulation.R`: an R script that performs the simulations reported in the manuscript (Section 5). The code allows to run the Benchmark scenario. The additional scenarios may be obtained by changing the parameter settings as defined in the manuscript.