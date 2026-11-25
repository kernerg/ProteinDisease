# Binary-disease validation of the selection-corrected correlation

This is the simulation collection used in Figure 2c. It contains 600 completed
fits: 100 independent simulated datasets at each generating correlation
0, 0.5, 0.8, 0.95, 0.99 and 1. Proteomic variance is 0.20 in each interval,
baseline prevalence is 0.05, and incident risk is 0.05 within each successive
risk set. The original simulation used residual correlation 0.25; the correction
uses its stated auxiliary model. The synthetic sample has 30,000 individuals
and the shared G_FULL protein geometry.

## Collect the saved fits

Run `03_collect_results.R ANALYTICAL_RESULTS.tsv TASKS.tsv OUTPUT_DIRECTORY`.
The resulting `corrected_results.tsv` belongs in
`01_simulations/primary/rp_selection_validation/full/summary/` under the results
root. `figures/main/fig02.R` reads this collection explicitly. The Gaussian
`rp_onestep_validation` collection is a different supporting experiment.

The collector uses the final normalized estimates from the analytical-SE
campaign. It validates the complete selection-functional SE label, normalization
version, original task identifiers, generating parameters and replicate counts.
It does not substitute raw correlations or silently drop failed results.

## Provenance recovered on 25 November 2026

The original binary outcomes and model fits are in
`Simulation/primary/rp_onestep_validation/binary_end_to_end_full_v1` under the
historical results root. Their original producer is
`workflow/simulation/rp_onestep_validation/09_binary_end_to_end_full.R` in the
archived working code. The task selection is recorded in
`/n/scratch/users/g/gak638/rp_feasible_oct15/tasks.tsv`.
The correction was computed by `/n/scratch/users/g/gak638/rp_final_oct15/one.R`
and its `core.R`; the normalized mapping was subsequently supplied by
`/n/groups/price/gaspard/normalization_rollout_oct17/rp_sim_mapping.R`.
The final normalized points and full-functional analytical SEs are in
`/n/groups/price/gaspard/rp_analytical_se_oct26/replicate_SE_results.tsv`.
Historical analytical jobs were 57607495 and 57607496.

A saved binary dataset was checked directly: C0/C5/C10 contain only 0 and 1,
are nested, and have counts 1500/2925/4279 among 30,000 individuals. All 600
normalized O2 estimates match the supplementary analytical-SE collection.
The earlier, pre-normalization correction files differ slightly and are not
used as the final point estimates.

The corrected collector and main plotter are integrated here. The historical
synthetic-data-to-fit producers above still require relocation away from their
archived absolute paths before this particular campaign can be claimed as an
independent fresh rebuild from the public package. Do not confuse saved-result
replay, which has passed, with that remaining producer-integration work.
