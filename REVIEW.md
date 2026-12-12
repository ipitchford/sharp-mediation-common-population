# Internal review: objections and responses

This file records the substantive objections raised during internal review of the manuscript and how each was resolved. The review comprised five independent readings (editorial, proof and methodology, literature and data, applied practice, and an adversarial reading), an adversarial audit of the proofs, and independent numerical checks. It is not external peer review.

## Correctness

- **Is Theorem 2 (sharp range) correct?** The proofs of Theorems 2, 4, 6, 10 and 11, Proposition 5 and Corollary 7 were reconstructed line by line; no error was found. Independently, a linear-programming oracle written from the model definition (vertex enumeration of the latent mediator polytope, one type per vertex, anchors handled by grid search and by branch and bound with box relaxations) reproduced the school endpoints to 1e-9 and never exceeded the formula on 160 random tables (110 two-level tables with certified outer bounds, 50 three-level tables with inner values; worst discrepancy 9e-10). One apparent excess of 2.6e-6 in a first run was traced to the solver's default feasibility tolerance and disappeared at tolerance 1e-10.
- **"At most one S_i is positive" was asserted without proof.** Added as Lemma 1 with a one-line proof, together with the reason why a level with S_i > 0 has exactly one pair of each sign.
- **The transport step cites an unnamed criterion.** The cut conditions are now attributed to Gale's supply-demand theorem.
- **Several compactness and continuity steps are brief.** Retained, with the steps spelled out where they carry weight (strict positivity, scalar factor, certificates). These are standard arguments; a fully expanded appendix was judged not to change any claim.

- **Adversarial proof audit.** Two separate audits targeted (i) Theorem 2 and Corollary 3 and (ii) Theorems 4 and 6, Proposition 5, Corollary 7 and the school witnesses. Neither found a counterexample or a proof gap. They confirmed the self-match bound, the transport cut conditions, the breakpoint evaluation and the code, the decreasing-differences coupling, the prevalence limits, the cubic discriminant, and the witnesses (all 256 atoms of a compatible population positive). Two repairs followed: the binary case of Corollary 3 is now stated as an equivalence (sharp exactly on the knife edge), and the worst-case constructions are described as approaching, not attaining, the suprema and infima when all cells must be positive.

## Novelty and literature

- **The common-population restriction is not new as a source of non-sharpness.** Agreed. Margin-compatibility failures of sensitivity bounds are known for the E-value of a total effect (Sjölander 2020) and for the marginal sensitivity model (Dorn and Guo 2023). The abstract and introduction now claim only the mediation-specific results: confinement of the incompatibility to one level, the explicit correction, the O(K) sharp formula with constructive converse, the exactness test, and the exact analysis of the one-event approximation.
- **Missing references.** Added nonparametric bounds without caps (Sjölander 2009; Kaufman, Kaufman and MacLehose 2009; Miles et al. 2017), the broader mediation sensitivity literature (VanderWeele 2010; Imai, Keele and Yamamoto 2010; Tchetgen Tchetgen and Shpitser 2012), definitions of natural effects (Robins and Greenland 1992; Pearl 2001), the E-value (VanderWeele and Ding 2017) and the source of the odds-ratio inequality (Lee 2011). All DOIs were checked against Crossref or arXiv.
- **"Sharp" means different things in different papers.** A definition (pointwise attainability at the given data) now precedes the main text.

## Data and examples

- **School counts.** The counts 43/308, 40/63, 43/439 and 30/54, the totals, the eight schools with four randomised to the programme, and the timing of mediator and outcome were checked against the open-access version of Rijnhart et al. (2023). Only these published aggregate counts are used. The cholesterol counts (669/751, 1081/1167, 332/365, 1426/1523) were checked against Table 1 of the technical-report version of Cai et al. (2008).
- **Randomisation and clustering weaken the common-population premise in a finite sample.** Agreed. Allocation was by school, four schools per arm, with complete cases only. The example is now presented as an illustration, with a fragility statement (three outcome labels reverse the direct-effect exclusion) and an explicit limitation.
- **Yes/No verdicts on margins of thousandths of a percentage point.** The joint table now says "excluded/admitted", the text states that these are mathematical comparisons with almost no empirical separation, and the limitations call for an uncertainty analysis suited to the design.
- **The witnesses are strictly positive but not mild.** The manuscript now reports the 16-fold and 10-fold differences in intention between latent types and the reversal of the latent effect across arms, notes that this is the case the approximation's authors flag as unprotected, and points to the movement analysis that quantifies the reversal needed.
- **A claimed arithmetic discrepancy with the 2024 paper's illustration.** Removed. The manuscript reports only its own computed thresholds.
- **Literal reading of the 2024 independence assumption.** The manuscript now states that under that reading with positivity the identified set collapses, so non-sharpness there is immediate; the positive witness is retained as a population satisfying even the literal assumptions.
- **Transcription of the 2024 bounds.** For both printed tables at the caps quoted, the transcribed bounds coincide exactly with the simple Ding-VanderWeele terms, so the comparisons do not depend on the transcription of the extra terms.

## Readability and practice

- **The paper was too dense for practitioners.** Added a plain-language opening, a status box, a claims table, a notation table, a causal diagram, a practical guidance box, a limitations section and a plain-English summary. Sentences were joined and signposted.
- **What does an analyst gain?** Added Corollary 3, an exact test from the mediator shares alone of whether the classical Ding-VanderWeele lower bound is already sharp. For a binary mediator it is sharp only on a knife edge, so the sharp formula should be used; with many levels and no dominant level the classical bound is often exact. Checked exactly on 3000 random tables.
- **Calculator accessibility.** Added a live region announcing results, an alert region for errors with invalid fields marked, help text linked to inputs, higher-contrast input borders, keyboard-reachable scrollable tables, table captions and header scopes, hidden decorative glyphs, and slider value text. Arithmetic code unchanged; the calculator tests pass. It makes no network requests.

## Not changed, with reasons

- **Splitting the paper or moving survival and general-mediator results to appendices.** Kept in one paper with signposting, since they reuse the same construction; the claims table ranks them.
- **Adding inference (for example a cluster bootstrap).** Outside the scope of an identification paper and not possible from aggregate counts by school; stated as a limitation.
- **Elicitation or benchmarking of caps.** Outside scope; stated as a limitation.
