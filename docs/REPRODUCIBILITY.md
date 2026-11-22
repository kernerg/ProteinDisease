# Reproduction status

The code is organized around the prepared study SourceData and a separate
Results directory. Some raw-export preparation scripts are also supplied.
Access to participant-level inputs is required; no such data are distributed.

The prepared inputs were checked across all125 diseases for participant/fold
alignment, cumulative diagnoses, covariate design, protein-source location and
incident case counts. These input checks do not establish that every fitting
and rendering stage has been replayed from a clean Results directory.

The following checks remain before a complete reproduction claim:

- Finish the full-interval temporal comparison. The exact production route
  reproduced one disease; the remaining point fits need completion.
- Complete and review the alternative-ranking collection, including explicit
  eligibility exclusions and invalid primary-reference held-out fits.
- Numerically compare the SourceData geometry adapter with the production
  cross-modality geometry, including fixed feature directions and probe seeds.
- Complete paired uncertainty for full-sample versus fold-wise PDV in
  Supplementary Table3. Its two marginal SEs cannot supply a paired test.
- Incorporate the BPR supplementary analysis producer and finish the remaining
  preparation/retained-design replay checks.

Earlier-design sensitivities remain labeled. They must not be substituted for
current-design results. Plotting clips selected displayed values at natural
boundaries while the numerical estimates remain unbounded.

This document states scientific reproduction limits. Internal job histories,
cluster-specific investigation notes and release checkpoints are maintained
outside the public repository.
