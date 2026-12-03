# STbayes 1.3.0

## New features

- Individuals can now enter and leave the population during the diffusion (e.g. births and deaths). Supply optional ```t_in``` and ```t_out``` columns in ```event_data```. Individuals contribute to the likelihood, to others' social information, and to the OADA risk set only while present, and are censored at ```t_out``` if they leave before learning. Entries and exits split inter-event intervals; the new ```get_intervals()``` returns the intervals so that dynamic networks, time-varying ILVs and transmission weights can be supplied for each one. ```import_NBDA_STb()``` reads the ```presenceMatrix``` of NBDA data objects. Not yet supported in ```import_user_STb2()``` or ```STb_lfo()```.

## Bug fixes

- Individuals who did not learn during the observation period (```time > t_end```) now coerced to ```time = t_end + 1``` within their trial when imported.

- Fixed bug in OADA models with transmission weights: the set of individuals who could have learned at each event was computed from the weighted knowledge state, so informed individuals with weights other than 1 were not excluded, and naive individuals were not counted with weight 1. The Stan code now correctly uses the binary knowledge state. OADA models created without transmission weights are unaffected.

- Fixed bug in OADA models with multiple trials where trials did not all contain the same individuals. OADA models where every trial contains the same individuals are unaffected.

## Documentation

- Added a section on individuals entering and leaving the population to the Advanced recipes vignette.

- Added a section to the Advanced recipes vignette that better defines the intervals used for dynamic networks, time-varying ILVs, transmission weights and presence intervals.

- Made the interval notation consistent across the Getting started and Advanced recipes vignettes and the ```import_user_STb()``` documentation.

# STbayes 1.2.0

## New features

- Package now supports generating multinetwork models where the strength of social transmission is constrained to a single value for all networks.

- Using STb_summary() on an OADA model now includes $s'$ summary statistics, rather than only $log(s')$.

- Package now supports datasets with different numbers of individuals in each trial.

## Bug fixes

- Fixed bug where supplying non-character ILV names would throw an uncaught error.

- Fixed bug where supplying asymmetric networks with self-loops would clobber imported edge-weight values.

- Fixed bug where %ST was not calculated correctly and would exceed 1 when using multiplicative ILVs.

- Fixed bug where hi-rez mode would throw an uncaught error if users did not supply transmission weights.

## Documentation

- Updated guidance for model comparison in the Getting Started vignette, include about ```p_worse``` feature in loo for model comparison. Please update loo, if you haven't recently!

# STbayes 1.1.0

## New features

- Package now supports PSIS-LFO-LOOCV as another tool for for model comparison (inspiration from [Bürkner, Gabry & Vehtari 2020](https://cran.r-project.org/web/packages/loo/vignettes/loo2-lfo.html)).

- Package now supports time-varying and trial-varying edge-weights when networks are given as posterior draws. Before, varying networks were only supported when edge-weights were point estimates. 

- Estimating acquisition times in generated quantities block has been optimized, now supports when using float event times and when supplying posterior draws of edge-weights.

## Changes

- If importing network edge-weights as draws from posterior distributions, arrays must have named dimensions for my sanity and yours. Please see [this vignette](../articles/advanced_recipes.html#edge-weight-uncertainty) for more details.
- The example code for plotting PPCs in the [Getting Started vignette](../articles/getting_started.html) is now more generalisable, addresses cases where trials may have different numbers of individuals, and clarifies how to handle demonstrators.

## Bug fixes

- Fixed bug where demonstrators were not excluded from prediction set when using ```generate_STb_model(est_AcqTime=T)```
- Fixed bug when estimating acquisition times using Weibull shaped hazards

## Documentation

- Added [vignette for Weibull-shaped hazards](../articles/weibull_shaped_hazards.html).
- Added [vignette for LFO-CV](../articles/LFO-CV_model_comparison.html)

# STbayes 1.0.0

- Initial release accompanying the published paper.
- Note: this release was tagged as V1.0 on GitHub, but the package version field was mistakenly left as `0.0.0.9000`.

# STbayes 0.0.0.9000

- development version
