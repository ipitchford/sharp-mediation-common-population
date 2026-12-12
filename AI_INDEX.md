# AI index

Machine-oriented map of this evidence package. All paths are relative to this folder.

## Main object

- [manuscript.pdf](manuscript.pdf) and its source [manuscript.tex](manuscript.tex); figure [results/thresholds.pdf](results/thresholds.pdf); the causal diagram (Figure 1) is drawn in the source.
- Subject: sensitivity analysis for natural direct and indirect effects (causal mediation) under unmeasured baseline mediator-outcome confounding, with risk-ratio caps D, H (confounder-mediator, directional), G (confounder-outcome) and, for the mediational E-value approximation, F (one mediator event).
- Offline calculator: [mediation-calculator.html](mediation-calculator.html) (no network access).

## Claims (numbers as in the PDF)

| Claim | Statement | Status | Evidence |
|---|---|---|---|
| Lemma 1 | At most one mediator level needs the pooling correction S_i | Proved | written proof |
| Theorem 2 | Sharp identified set of the natural treated risk theta under caps D, H, G with one latent law for both arms; O(K) arithmetic | Proved | [mediation.py](mediation.py), [independent/break1.py](independent/break1.py), [independent/break2.py](independent/break2.py), [checks/vertices.py](checks/vertices.py) |
| Corollary 3 | Exact test of when the classical lower bound theta_obs/B(D,G) is sharp; binary mediator only on a knife edge | Proved (new in this version) | [independent/ext_rule.py](independent/ext_rule.py) |
| Section 6 | Same closure under strict positivity; exact caps or a single combined factor do not restore sharpness of the 2024 bounds | Proved; rational enclosures | [factor.py](factor.py), [results/factor.csv](results/factor.csv) |
| Theorem 4 | Exact range for the one-event mediational E-value model via two anchors and a three-type coupling | Proved | [proxy.py](proxy.py), [results/proxy.csv](results/proxy.csv) |
| Proposition 5 | Worst-case bias G (one event capped); known odds-ratio inequality (two events) | Proved (second part known) | written proof |
| Theorem 6 | Sharp prevalence criterion for validity of the approximation across a class of studies | Proved; Bernstein certificate | [prevalence.py](prevalence.py), [results/prevalence.csv](results/prevalence.csv) |
| Corollary 7 | Exact cap thresholds when only one effect ratio is reported | Proved | [checks/summary.py](checks/summary.py) |
| Theorem 8 | One latent law attains the pointwise survival envelope at all times; restricted means | Proved | [checks/edges.py](checks/edges.py) (regression) |
| Proposition 9 | Dominated-kernel version for general mediators | Proved | written proof |
| Theorem 10 | Sharp bounds with caps on individual mediator transitions | Proved | [movement.py](movement.py), [results/movement.csv](results/movement.csv) |
| Theorem 11 | Joint event and transition caps under stated sufficient conditions | Proved | [joint.py](joint.py), [results/joint.csv](results/joint.csv) |
| Section 3, 7.2 | School example: sharp upper bound 0.212719 below control risk 0.223720 at caps 2; two strictly positive witness populations | Exact arithmetic on published aggregate counts | [audit.py](audit.py), [checks/witness.py](checks/witness.py), [data/tables.csv](data/tables.csv) |

## Boundaries of the claims

- Identification at fixed proportions only; no sampling error or inference; school decisions are fragile (three outcome labels).
- Baseline confounding only; no treatment-induced mediator-outcome confounder.
- The common-latent-population premise is a property of the randomised design in distribution, not of a finite cluster sample.
- No guidance on which caps are plausible.
- The general phenomenon that margin compatibility affects sharpness is known in other settings; novelty is limited to the statements listed above.

## Verification

- [verify.py](verify.py) regenerates all result CSVs byte for byte; `--full` adds LP, calculator and interface checks. Recorded run: [results/replay.txt](results/replay.txt).
- [independent/](independent/) holds an LP oracle written from the model definition, used to test Theorem 2 and Corollary 3.
- [REVIEW.md](REVIEW.md) lists objections raised in internal review and how each was resolved.
- AI-assisted; internally checked; not peer reviewed; not formalised in Lean or any proof assistant.

## Data

- [data/tables.csv](data/tables.csv): published aggregate counts (school smoking-prevention study; cholesterol trial table). No individual records.

## Licences

Text, figures and data compilation CC0-1.0 ([LICENSE-TEXT](LICENSE-TEXT)); code MIT ([LICENSE-CODE](LICENSE-CODE)).

## Release records

- Version 0.1.0-candidate; DOI [10.5281/zenodo.25136227](https://doi.org/10.5281/zenodo.25136227); all versions [10.5281/zenodo.25136226](https://doi.org/10.5281/zenodo.25136226); repository https://github.com/ipitchford/sharp-mediation-common-population; page https://evidencepress.org/releases/sharp-mediation-common-population/
- [CITATION.cff](CITATION.cff) and [.zenodo.json](.zenodo.json): citation and deposit metadata (creator Anonymous).
- [REPLAY_RECEIPT.md](REPLAY_RECEIPT.md) and [ENVIRONMENT.txt](ENVIRONMENT.txt): the release replay from a fresh extraction, with negative controls.
- [RESEARCH_GATES.json](RESEARCH_GATES.json): contribution map, sources read, limitation triage.
- [.github/workflows/verify.yml](.github/workflows/verify.yml): research CI (digests, quick and full replay, independent checks).
- [SHA256SUMS](SHA256SUMS): digests of every file.
