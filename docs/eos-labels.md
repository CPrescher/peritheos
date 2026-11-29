# EOS labels and reconstruction status

A label describes **one EOS record and one check**. It does not rate a material,
publication or library: one material can hold a published EOS, an independent
refit and a diagnostic record with different labels.

The caveats on this page apply to every record that carries a label. They are
stated here once; individual records and reports do not repeat them.

## Headline: reproduction

Each curated EOS record has a `check` block whose `reproduction` is one word
and whose `compared` says what that word refers to:

| Word | Meaning | What it does not establish |
|---|---|---|
| **reproduced** | The comparison named by `compared` met the stated criterion: a refit of the source data gave the published coefficients (`published_fit`), a stored Peritheos refit was recovered under its own inputs (`peritheos_refit`), or the rebuilt source equation met its checkpoints (`source_equation`). | Experimental accuracy, phase stability, recommended use or replay of the authors' full workflow. |
| **close** | The comparison gave similar coefficients but did not meet the full criterion. | Statistical equivalence or exact coefficient recovery. |
| **disagrees** | The comparison was made and did not match. | The cause, an error in the paper, or permission to replace its coefficients. |
| **untested** | Nothing could be refitted (`none`), or only the source equation or its checkpoints were rebuilt (`source_equation`). | Failure. `untested` is not a negative result and must never be shown as one. |

| `compared` | What the headline refers to |
|---|---|
| `published_fit` | A refit of the source data, compared with the published coefficients. |
| `peritheos_refit` | A replay of a stored Peritheos refit under its own inputs and objective. It says nothing about the original paper. |
| `source_equation` | The source's own equation or calculated checkpoints were rebuilt; no data were refitted. An `untested` record can therefore still have a verified equation. |
| `none` | Nothing could be refitted or compared. |

For `close` and `disagrees`, `why` is one generated line saying why the refit
missed parity. It is built from the audit's coefficient table and stored
errors and says nothing they do not:

- Each coefficient that failed a criterion is named with the refit and
  published value, its unit (volume in Å³ per conventional cell) and the
  signed relative difference of the refit, then what the difference exceeds:
  *twice the combined error*, *the agreement limit* or *the published error*
  ([defined below](#what-parity-compares)), or an audit's own relative limit;
  a row's `similar_criterion` says which criterion its agreement screen was. Example: "Refit vs published: K0
  263.7 vs 256 GPa (+3.0%) differs by more than twice the combined error."
  Names and published values print as the record summary prints them (`dK/dT`,
  `9.224e-05`); the refit has at most one more digit.
- A coefficient that fails two criteria is named once: "V0 (+2.9%) and K0
  (-15.2%) differ by more than twice the combined error; K0 also by more than
  the agreement limit."
- A difference of 100% or more (a coefficient at a bound or with a changed
  sign) is given by the two values only, without a percentage.
- When the line would exceed 160 characters it keeps the percentages and drops
  the values, then names the smaller differences without a percentage;
  coefficients failing different criteria may share one clause ("...or the
  agreement limit"). Up to four failing coefficients are all named; with more,
  or when even the names do not fit, the line counts them and names the three
  largest.
- A `close` record with no failed criterion names the coefficients that could
  not be tested against the combined error and why: the paper gives no error,
  the refit gives none, or neither does. Example: "All coefficients are within
  the agreement limit; the paper gives no error for V0, so it could not be
  tested against twice the combined error." Where the published error decided
  the screen, the line says "within the published error". A coefficient the
  record holds fixed is not a candidate for the test and is not named.
- A refit whose coefficients the data do not determine
  ([below](#what-parity-compares)) gives both objective values instead of
  coefficients: "Refit vs published: the published coefficients give an RMSE
  of 3.18 GPa against 0.941 GPa at the refit minimum; the data do not
  determine the coefficients."

## Warning

`warning` is null for almost every record. When set, it states an explicit usage
restriction, such as "do not use for pressure calibration". In a bundled
record its wording is fixed by the stored restriction code; a user file may
write its own `check.warning`. `warning_reason`, when written, says in one
clause why the restriction applies to this record. A positive headline
never hides a warning. A reproduced fit can still describe its data poorly;
reproducing a poor fit is still reproduction. Fedotenko (2020) Pd with fixed
K'=4 is such a case; see its
[audit](literature-reproductions/palladium-fedotenko-2020-audit.md).

When choosing a material's default record (`default_records`), maintainers
prefer a `reproduced` record, then `close`, then `untested`, and avoid one that
`disagrees` or carries a warning. Default selection is a maintainer decision;
the default's own headline and warning still apply. A default is not globally
best, valid at arbitrary conditions or experimentally proven.

The exact field layout is defined in [EOSMAT v5](eosmat-v5.md). Standalone user
files need no `check` block; loading a file never gives it a positive label.

## Detailed outcome codes

The per-material audit sidecar (`peritheos/data/audits/<id>.audit.json`), the
[reconstruction ledger](primary-eos-refits.md) and older files keep the detailed
codes. Keep them unchanged when exchanging existing records.

| Code | Headline | Meaning |
|---|---|---|
| `parity` | reproduced | Every free coefficient, or the identified source calculation, met the stated criterion. |
| `similar` | close | Every compared free coefficient passes the similarity screen below, but parity is not met. |
| `parity_not_achieved` | disagrees | Ledger code: a reconstruction failed its criterion, or a dedicated audit found an unresolved published-coefficient mismatch. |
| `not_reproduced` | disagrees | Native EOSMAT code: the named reconstruction has a documented unresolved problem. It applies to that reconstruction, not to every EOS of the material. |
| `not_refittable` | untested | Observations or reduction inputs are insufficient for a full refit. A subset or equation check may exist. |
| `source_reconstruction` | untested | A source calculation was rebuilt without refitting the full coefficient set. Calculated curves are not measured observations. |
| `not_assessed` | untested | No result for this check. |

## What "parity" compares

For the generic fit comparison, **every free coefficient** must satisfy both the
combined-error comparison and the numerical similarity screen:

\[
|p_{\mathrm{refit}}-p_{\mathrm{source}}|
\leq 2\sqrt{s_{\mathrm{source}}^2+s_{\mathrm{refit}}^2}.
\]

The square root is the **combined error** of the two values, so the test asks
that they differ by at most twice the combined error; a coefficient whose
source or refit error is missing cannot be tested against it.
\(s_{\mathrm{source}}\) is the published error exactly as the record stores
it: it is not converted to one standard error, so where a record states a 95%
level, that 95% width enters the sum unchanged. \(s_{\mathrm{refit}}\) is the
refit's error as the audit records it (the fit's standard error in the generic
refit). Source confidence convention, error model, covariance, weighting,
fixed constraints and row selection still matter; the rule is not a universal
95% confidence claim.
Fixed/adopted coefficients do not become independently recovered coefficients
because a comparison keeps them fixed.

| Coefficient | Numerical similarity limit |
|---|---|
| `V0` | 5% relative difference |
| `K0` | 15% relative difference |
| `K0_prime` | 1.0 absolute **or** 20% relative difference |
| `gamma0`, `q`, `theta0` | 25% relative difference |
| `alpha...`, `dK_dT` | 30% relative difference |
| Other coefficients | 20% relative difference |

A coefficient's **agreement limit** is its limit in this table, or the
criterion a dedicated source audit records instead: a stricter or explicitly
documented alternative, such as agreement within the printed source error width
(the **published error**). The published error is not always the stricter
test: a small error can be wider than a table limit (Yamazaki 2012 beta, 0.541
vs 0.8 ± 0.3, passes it and fails the 20% limit). A comparison row records the
criterion that decided its `similar` flag in `similar_criterion`, and `why`
names it:

| `similar_criterion` | Decided by | `why` names |
|---|---|---|
| absent or `agreement_limit` | this table | the agreement limit |
| `published_error` | the printed source error | the published error |
| `relative_limit` | one relative limit the audit applies to every coefficient, stored in `similar_relative_limit` | the audit's 5% limit (for 0.05) |
| `joint_fit` | the joint-fit rule below | see below |
| `objective_minimum` | the objective-minimum rule below | see below |

**Joint fits.** When the published coefficients come from one simultaneous
fit of several materials, a record's coefficients are judged with the whole
fit. The joint fit is reproduced only when the replay's minimum of the source
objective is not lower than the objective at the published coefficients; if
the replay finds a lower minimum it has found a different solution, and no
coefficient of it is similar, whatever its own difference. Each
coefficient's own agreement with its printed error is still recorded
(`within_reported_error`), and a record none of whose coefficients fails on
its own says so: "Refit vs published: K0' 5.86 vs 5.88 (-0.3%) is within the
published error, but the joint fit does not reproduce the published
coefficients." The Dorfman et al. (2012) co-compression records follow this
rule.

**Undetermined coefficients.** When the data do not determine a refit's
coefficients (the refit-ledger row says `refit_coefficients: not_determined`
and records the evidence: the numerical rank of the scaled Jacobian at the
refit minimum and the coefficients at a bound), no coefficient is compared,
since another numerical build stops at different coefficients with the same
residual. The same rule as for joint fits decides: the published fit is
reproduced only if the replay's minimum of the objective is not lower than
the objective at the published coefficients (within 0.1%). Every
coefficient's row carries that verdict as `similar` with
`similar_criterion: objective_minimum`, and `why` gives both values, which
the audit stores as `fit.published_rmse_gpa` and `fit.rmse_gpa`. The
Benedict et al. (2014) and Correa et al. (2008) diamond double-Debye records
follow this rule.

The rule has a limit that belongs to its reading: the objective is evaluated
on the data the replay has. Where those differ from the authors' data (a run
that is not published, rounded inputs), the replay finds a lower minimum
than the published coefficients give, so the rule can only report "not
reproduced"; it says that the published coefficients are not the minimum for
the available data, not that the authors' fit is wrong. This holds for joint
fits and for undetermined coefficients alike.

**Similar** means each free coefficient passes either the combined-error
comparison or its agreement limit; **parity** requires both. Agreement within printed widths without a reconstruction covariance, or
at printed precision, is not a formal combined-error result.

## Qualified results and comparison scope

The audit records what was compared:

| Scope | What was checked |
|---|---|
| `parameter_agreement` | Coefficients agree under the recorded constraints and criterion. |
| `author_workflow` | Replay of the author's inputs, selections, calibration and fitting procedure. A parameter match alone is insufficient. |
| `independent_refit` | A separately defined Peritheos analysis reproduces under its own inputs and objective. This is not source-author parity. |
| `source_equation` | The source equation or calculated checkpoints were reproduced; this is not an independent data refit. |

Qualifiers such as **conditional parity** or **within reported parameter errors**
narrow a result; they do not remove its limits. Matching central values does not
reproduce uncertainties, calibration or weighting. A cold-branch reconstruction
does not establish a thermal fit. Reproducing a stored refit does not reproduce
the original paper.

[Reconstruction reports](reconstruction-reports/index.md) show each comparison
and coefficient graph; a report is not source-author or physical validation.
Older v4 assessment fields are described in
[EOSMAT v4](eosmat-v4.md#a-consistent-reconstruction-assessment).

## Source-validation status

Source review is a separate axis from reconstruction. A record's
`check.source_check` renames the `scientific_validation.status` code that the
audit sidecar keeps, and `check.source_note` says what the check found for
this record (a curated per-record note, else the check's verbatim finding):

| `source_check` | Stored status | Meaning |
|---|---|---|
| `verified` | `primary_source_validated` | Equation, coefficients, conventions and qualifications were traced to the primary source; for a refit, its inputs and analysis are traceable. Not fit parity or physical accuracy. |
| `unresolved` | `not_reproduced` | A documented unresolved reconstruction problem is retained with its affected scope and use restrictions. Executable diagnostic access is not a recommendation. |
| `deferred` | `deferred` | Source or model mapping is unresolved; the record is kept as evidence and excluded from ordinary executable loading. |
| `pending` | `pending_primary_source_check` | An unreviewed user or staged record. Structural validity and numerical construction do not change this. |

See the [validation guide](validation.md) and
[contribution requirements](adding-materials-and-eos.md) for eligibility. An
explicit **do not use** restriction remains binding whatever the other labels say.

## Record origin

| `record_kind` | Meaning |
|---|---|
| `published` | A literature parameterization with its published values and qualifications. |
| `refit` | Independently fitted coefficients with their own observations, objective, constraints and provenance. |
| `derived` | A declared construction from other equations or source relationships, with its own provenance and checks. |
| `diagnostic` | An inspection, teaching or exploratory record; not a recommendation for predictions or pressure calibration. |

A published record is not automatically validated, a refit is not automatically
more accurate, and a diagnostic result never replaces the published record.
