# Mass-spec candidates enter by evidence ratio

_Supersedes [ADR-0018](0018-mass-spec-candidates-enter-by-likelihood-ratio.md) on the likelihood ratio, and [ADR-0020](0020-outside-structures-enter-the-unknown-weight-by-likelihood-ratio.md) on the likelihood ratio and on the source of $\rho$. The weight formula, the outside rate and the bins of both stay valid._

A proposed structure now enters by its **evidence ratio** $r_j$ in place of its likelihood ratio. feature-probabilities fits it and exports its log, one value per proposed structure (its ADR 0008). The mass-spec file carries that value in its last column, `log_evidence_ratio`. The default **unknown rate** $\rho$ of `launch` changes from 1.4 to 1 with it.

For a feature with $n_f$ proposed structures, let $u_j$ be the fitted score of structure $j$ and $z_f$ the fitted score of the unknown molecule. Then

$$\ln r_j = u_j - z_f + \ln n_f.$$

The weights keep their form. A candidate's weight is its prior times $r_j$, and the unknown weight is

$$W_{U,f}=\rho\,n_f+\tau\sum_{j\in\text{outside}(f)}r_j.$$

## Why

**The evidence ratio predicts better.** The likelihood ratio reads the CSI:FingerID score alone. The evidence ratio also reads the score of the molecular formula, the rank and the confidence of SIRIUS. On held-out ground-truth features that SIRIUS did not train on, it lowers the log-loss from 1.608 to 1.404 in positive mode and from 1.586 to 1.495 in negative mode.

**The formula does not change.** With every prior, $\rho$ and $\tau$ at 1, the weights of a feature are $n_f e^{u_j-z_f}$ for each structure and $n_f$ for the rest. The factor $n_f$ cancels, and the posterior is the one that feature-probabilities fitted. The term $\ln n_f$ is in $r_j$ for this reason.

**$\rho$ changes meaning.** The score $z_f$ already holds the odds of the unknown molecule in the ground truth. $\rho$ is now a correction to those odds, and 1 means "as in the ground truth". A value fitted for the likelihood ratio, such as 1.4 or 1.314, would count the odds twice. The default therefore changes in the same change as the column. 1 is a lower bound for field data, because a library compound is more likely to be listed than a field molecule.

## Consequences

- The loader accepts only the new header. A file with the two densities is refused, and the error names the expected header. There is no fallback, so an evidence ratio and a likelihood ratio never mix.
- $n_f$ is part of the value. The scope preparation must write every row of a feature. A dropped row would make the $n_f$ that `acol` counts differ from the one in $r_j$.
- An inference prepared with the old format must be prepared again.
- $\tau$ keeps its meaning. A value tuned with likelihood ratios must be checked again.
- `--max-log-ratio` caps the log evidence ratio. It was made for the tails of the likelihood ratio, and an evidence ratio should not need it. The default stays no cap.
- `settings.json` records `calibration_model_id`. A calibration model has no artifact path any more.
- The model validation simulates scores from two known densities. It writes the log likelihood ratio in the `log_evidence_ratio` column. That value holds no odds of the unknown molecule, so the $\rho$ of a scenario stays $\lambda/N$ and not 1. The inference on a scenario gives the same results as before.

## Considered options

- **Read both formats.** Rejected. The two need different values of $\rho$, and a file does not say which $\rho$ a launch will use.
- **Keep $\rho=1.4$ until a new fit.** Rejected. It would count the odds of the unknown molecule twice.
- **Put the value in `log_correct_density` and 0 in `log_incorrect_density`.** `acol` would run with no change. Rejected, because neither column would hold a density, and an old $\rho$ would pass unnoticed.
