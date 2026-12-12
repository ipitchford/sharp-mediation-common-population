# Sharp sensitivity bounds for causal mediation when both arms share one latent population

Research manuscript, code and data · 12 December 2026 · Author: Anonymous

Version 0.1.0-candidate. DOI [10.5281/zenodo.25136227](https://doi.org/10.5281/zenodo.25136227) (all versions: [10.5281/zenodo.25136226](https://doi.org/10.5281/zenodo.25136226)). Repository https://github.com/ipitchford/sharp-mediation-common-population. Page https://evidencepress.org/releases/sharp-mediation-common-population/

## What this is

Mediation analysis asks whether an intervention works *through* an intermediate variable (the mediator). An unmeasured factor that affects both the mediator and the outcome can distort that answer, and sensitivity bounds say what range of answers remains possible if such a factor is at most a stated strength. Published risk-ratio bounds for natural direct and indirect effects treat each mediator group separately and can implicitly give the two randomised arms different populations. This package computes the sharp bounds that keep one population for both arms, gives an exact test of when the older bound is already sharp, and analyses the mediational E-value approximation exactly.

Start with **manuscript.pdf**: page 1 has a plain-language summary, page 2 a claims table and notation. Section 14 lists the limitations.

**Status.** AI-assisted research, internally checked, not peer reviewed. All theorems have written proofs; none is formalised in a proof assistant. The empirical example uses published aggregate counts only and concerns identification at the reported proportions, not sampling error.

## Try the published counts (offline calculator)

Open **mediation-calculator.html** in a browser with JavaScript and BigInt support. It runs entirely in the page; no installation or network connection is needed.

1. Leave the school data selected. In the group-composition analysis, untick the shared cap. Clear D, leave H and G at 2 and calculate. The upper risk is 21.272%, below the direct-null target of 22.372%. With the shared cap ticked, both directions are capped at once, which is a stronger model.
2. Switch to **Probability of one mediator event**, choose **No intention to smoke** and leave F and G at 1.6. The approximation excludes both zero-effect explanations; the exact model admits each separately. Choose **Intention to smoke** to see how changing the capped event changes the result.
3. Return to **No intention to smoke**. Enter 0.04, 0.05 or 0.08 as the maximum fraction moving out of that category. At 0.05 only a zero indirect effect is compatible; at 0.08 each zero is compatible separately (manuscript Theorem 11 and its application). An "unavailable" verdict does not rule anything out.
4. For new data, paste rows with the header `C_event,C_total,T_event,T_total`, one row per mediator category, comparing the same category across arms. Use the event mode only for two categories with interior treated outcome risks.

Do not infer a biological mechanism, statistical significance or individual behaviour from these calculations. Choose and defend the sensitivity caps independently of the resulting decision.

## Replay

Plain `python` with assertions enabled works; we used `uv run --no-project --python 3.12 python3 -I` (add `--with numpy --with scipy` where noted). Set `OMP_NUM_THREADS=1`.

| Command | What it checks | Time measured (one thread, Apple silicon) |
|---|---|---|
| `python verify.py` | regenerates the eight result CSVs in a temporary copy and compares them byte for byte (standard library only) | 20 s |
| `python verify.py --full` | also the vertex-LP crosscheck, the calculator arithmetic in Node.js and scripted interface events (needs NumPy, SciPy, Node.js with BigInt) | 17 s |
| `python independent/ext_rule.py` | Corollary 3 (exactness test of the classical bound) on 3000 random tables, exact rationals | 2 s |
| `python independent/check_published.py` | transcribed bounds of Sjölander and Waernbaum coincide with the simple terms at the quoted caps | under 1 s |
| `python independent/break1.py` | school-example endpoints against an independent linear-programming oracle (NumPy, SciPy) | 8 s |
| `python independent/break2.py` | 160 random tables (110 two-level with branch-and-bound outer bounds, 50 three-level inner values) against the oracle | 120 s |

The figure is `results/thresholds.pdf` (regenerate with `python figure.py`, needs Matplotlib). Typeset with `tectonic manuscript.tex` (XeLaTeX with Latin Modern OpenType fonts). Tested versions: Python 3.12, NumPy 2.3.5, SciPy 1.17.0, Matplotlib 3.10.8, Node.js 24. Check archive integrity with `shasum -a 256 -c SHA256SUMS`.

## Evidence map

| Claim (manuscript numbering) | Reproduction | Output |
|---|---|---|
| Theorem 2: sharp range; school numbers | mediation.py, examples.py, audit.py; independent/break1.py, break2.py | results/endpoints.csv, thresholds.csv, independent.txt |
| Corollary 3: when the classical bound is exact | independent/ext_rule.py | results/independent.txt |
| §6: scalar bounding factor does not restore sharpness | factor.py | results/factor.csv |
| Theorem 4 and its certificate | proxy.py | results/proxy.csv |
| Two positive witnesses (§7.2) | checks/witness.py | results/exact-null-witnesses.csv |
| Corollary 7: one reported ratio | checks/summary.py | results/replay.txt |
| Theorem 6: prevalence criterion | prevalence.py | results/prevalence.csv |
| Theorem 10: transition caps | movement.py | results/movement.csv |
| Theorem 11: joint event and transition caps | joint.py | results/joint.csv |
| Separate vertex enumeration with LPs and dual checks | checks/vertices.py, crosscheck.py | results/replay.txt, crosscheck.txt |
| Survival, movement and prevalence regressions | checks/edges.py | results/replay.txt |
| Calculator arithmetic and scripted control events | checks/check_calculator.py, checks/interface.py | results/replay.txt |

The browser code was tested in Node with scripted control events. These tests do not certify rendering or behaviour in every browser or with every assistive technology. The numerical tests use deterministic coverage of parameter space and say nothing about how often such cases occur in real studies.

## Data

`data/tables.csv` holds aggregate counts only.

- **MPP** (school smoking prevention): Rijnhart et al. (2023), Prevention Science 24(3), 408–418, https://doi.org/10.1007/s11121-021-01308-6. Arm 0 control, arm 1 programme; mediator 0 no intention and 1 intention to use cigarettes two months after the programme; success = cigarette use three months after it. Eight schools (four randomised to the programme), complete cases, 864 pupils.
- **LRC** (cholesterol): table as reproduced by Sjölander and Waernbaum (2024, Table 5) from Cai et al. (2008). Arm 0 placebo, 1 treatment; mediator 0 high and 1 low cholesterol; success = no coronary disease. Used as an arithmetic benchmark only.

## Numerical conventions

Ratios and endpoints are exact fractions unless a decimal enclosure or a midpoint is indicated; values in proxy.csv are rounded outwards. In proxy.csv, code 0 means no intention and 1 intention. In endpoints.csv, method `sharp` uses separate one-direction restrictions for the lower and upper limit, `both` imposes both caps simultaneously, and `SW` denotes the published binary formulas. In movement.csv the column G is also the active group-composition cap for directional or both. In joint.csv `outside` and `inside` mark two trial movement limits on opposite sides of a null crossing.

A minimal call to the main API:

```python
from mediation import study, bounds
a,b,q,p0,observed,p1 = study([(43,308),(40,63)],[(43,439),(30,54)])
lower,upper = bounds(a,b,q,G=2,H=2)
print(upper,p0,upper < p0)  # 184027/865119 83/371 True
```

The main routine uses the structural-zero convention of manuscript §4. Under strict mediator positivity, replace each level with treated risk one by its fixed control mass contribution (§6.1). The binary event code accepts interior treated risks only. A failed box budget or unresolved polynomial contact is not a certificate.

## Licences

Text, figures and data compilation: CC0-1.0 (LICENSE-TEXT). Code, including the calculator: MIT (LICENSE-CODE). The published counts are facts reported in the cited articles.
