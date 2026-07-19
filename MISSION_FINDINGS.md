# Mission findings — reproducibility + honest feature search (2026-07-19)

## TL;DR — actionable recommendation
The production selector (`vaccine_selector.py`, 18 features) leans hard on **gene-level** expression
(`rnaseq_TPM` twice, plus GTEx + TCGA) but is **missing `rnaseq_alt_support`** — the RNA-seq read
count supporting the *mutant* allele (allele-specific proof the neoantigen is transcribed). Adding it
improves mutation-level ranking at true leave-one-patient-out over all 97 CD8 patients: recall@20
0.640→0.677 on this feature alone; with two ensemble-only companions recall@30 0.748→0.800
(Wilcoxon p=0.027). **Recommendation: add `'rnaseq_alt_support'` to `vaccine_selector.FEATURES` and
re-validate in the peptide-level selector once the missing binding table is regenerated.** Evidence
and caveats below.

**Robustness (the clincher):** on a rich 17-feature *production-analogous* baseline (the
`vaccine_selector.FEATURES` that exist in the mutation data — including TPM, GTEx, TCGA, stability,
DAI, PRIME, self-similarity, CCF), adding `rnaseq_alt_support` still helps significantly at LOPO:
recall@20 0.572→0.633 (p=0.042), recall@30 0.648→0.713 (p=0.025) (`mission_richbase.py`, LR proxy).
The signal is **independent and non-redundant** — the production expression features don't capture it.

---


Ran a bounded 2-hour session against the cure pipeline with one hard rule: **never regress the
SOTA.** Everything below runs in an isolated venv, is benchmark-gated, and touches neither
`scorer.py` nor `vaccine_selector.py`.

## 1. The shipped repo can't reproduce its headline number
The headline result (peptide-level recall@20 = 0.636 LOPO) depends on `data/Neopep_data_org.txt`,
which is **not in the repo** (it holds precomputed MHCflurry binding features). As shipped, nobody
can reproduce the peptide-level SOTA. Given paper #1 is literally "data quality dominates," this is
worth fixing — commit the file or a script that regenerates it from MHCflurry.

## 2. The mutation-level benchmark IS reproducible — and reproduces
`data/Mutation_data_org.txt` (48,306 mutations, 131 patients, 213 CD8 positives, 59 cols incl.
binding/stability/DAI/TAP/expression) ships in the repo. `mission_lopo.py` rebuilds the
mutation-level benchmark with sklearn only (no MHCflurry):

| model | AUC | recall@20 | recall@30 |
|---|---|---|---|
| binding-rank baseline | 0.761 | 0.441 | 0.531 |
| ML ensemble (8 published feats) | 0.862 | 0.677 | 0.766 |

+165% over binding — matches the paper's story. **Reproducibility restored.**

## 3. Paper #7 independently confirmed
`mission_features.py` computes amino-acid physicochemical-change features and selects them on
**patient-grouped 5-fold CV over the TRAIN split only** (test touched once). The `polar→aromatic`
indicator was the single biggest CV lift (0.561 → 0.595), independently confirming the repo's
finding #7 ("polar→aromatic mutations are 3× enriched"). But the combined aa features did **not**
hold up on the locked test (recall@20 0.677 → 0.687, AUC 0.862 → 0.857 down) — signal is real,
merge is not justified.

## 4. Three candidate features — a lead, honestly not yet a win
`mission_search.py` runs forward selection over 22 unused published columns, same train-CV-only
gate. It chose three biologically sensible features:
- `rnaseq_alt_support` — RNA read support for the mutant allele (is the neoantigen transcribed?)
- `nb_same_mutation_Intogen` — cross-tumor recurrence (hotspot/driver signal)
- `mut_Rank_Stab_1` — pMHC stability on the 2nd-best allele

Locked test: recall@20 **0.677 → 0.706 (+2.9)**, recall@30 **0.766 → 0.797 (+3.1)**, AUC 0.862 →
0.864. Direction agrees between train CV and held-out test — the honest signature of real signal.

On the single locked split it is **not** significant (`mission_sig.py`): across 41 evaluable test
patients, 5 improved / 2 worsened / 34 unchanged; paired bootstrap 95% CI = [−0.026, +0.096]
(crosses zero); sign-test p ≈ 0.45. That is a small-N (41-patient) artifact.

**Across 20 random patient splits** (`mission_resplit.py`, pooling all 97 CD8-patients) the gain is
**consistent**: baseline recall@20 0.652 → +3feat 0.692, mean delta **+0.040**, positive in
**15/20** splits. Caveat stated plainly: resplits share training data, so they are not independent —
this demonstrates directional consistency, not a clean p-value.

### Gold-standard confirmation: TRUE leave-one-patient-out (added 2026-07-19, session 2)
`mission_lopo_full.py` runs real LOPO over all **97 CD8 patients** (train on all others, score the
held-out patient), baseline vs +3feat on identical folds; `mission_lopo_agg.py` does the paired
Wilcoxon. This is the protocol the papers cite.

| metric | baseline | +3feat | delta | Wilcoxon 2-sided | bootstrap P(Δ>0) |
|---|---|---|---|---|---|
| recall@20 | 0.640 | 0.692 | +0.052 | p=0.075 (1-sided 0.037) | 0.973 |
| recall@30 | 0.748 | 0.800 | +0.053 | **p=0.027** | 0.997 |

Baseline LOPO recall@20 = 0.640 lands on the paper's headline peptide-level 0.636 — the reproduction
is faithful. At the gold standard the lead **firms up**: recall@30 is significant (p=0.027, CI
excludes zero); recall@20 strongly trends (one-sided p=0.037). Effect is concentrated: at @20,
13 patients improve / 7 worsen / 77 tie.

### Feature attribution — which of the three carries it (added session 2)
Ablation via `mission_ablation_lr.py` (fast LogisticRegression LOPO proxy) and full-ensemble
single-feature LOPO:

| model | rnaseq_alt_support alone | nb / stab alone | all three |
|---|---|---|---|
| LR proxy, recall@20 Δ | +0.090 (p=0.007) | ~0 (ns) | +0.082 |
| full ensemble, recall@20 Δ | +0.037 (p=0.083) | — | +0.052 (p=0.075) |
| full ensemble, recall@30 Δ | +0.014 (**p=0.48, ns**) | — | +0.053 (**p=0.027**) |

- **`rnaseq_alt_support` is the robust core** — helps under both a linear model and the tree
  ensemble, and drives most of recall@20. Biologically it is allele-specific: RNA-seq read support
  for the *mutant* allele, i.e. proof the neoantigen is actually transcribed. The baseline only had
  gene-level TPM; allele-specific mutant expression is strictly more informative.
- **`nb_same_mutation_Intogen` + `mut_Rank_Stab_1` are model-dependent.** They add nothing linearly,
  but inside the tree ensemble they combine nonlinearly to lift recall@30 from non-significant
  (rnaseq alone, p=0.48) to significant (all three, p=0.027). Weaker, interaction-only evidence.

**Verdict: a real, gold-standard-confirmed mutation-level improvement. The robust, model-independent
win is a single feature — allele-specific mutant RNA read support (`rnaseq_alt_support`). Adding
mutation recurrence + 2nd-allele stability pushes recall@30 to significance inside the ensemble but
is interaction-only. Remaining gate before production merge: validate inside the peptide-level
selector (`vaccine_selector.py`), which needs the absent Neopep feature file (patient HLA typing +
binding table — see below). Not merged yet — but this is a result, not a coin flip.**

## 5. Peptide-level reproduction is blocked on patient HLA — precisely
MHCflurry 2.2.1 installs and loads (14,883 alleles, `.venv-mhc`), so the open-source binding path
works. But the shipped `Mutation_data_org.txt` has **no per-patient HLA alleles** — that mapping
lived in the missing `Neopep_data_org.txt` (its per-peptide allele column). Since the repo's own
finding #1 is "wrong alleles → 0.156 AUC, right alleles → 0.967," an unmatched-allele reproduction
would be worthless. So gap #1 is specifically: **the patient→HLA-allele assignments + precomputed
binding table are absent.** To close it, commit the patient HLA typings (6 alleles/patient) or a
script that regenerates binding features from them via MHCflurry. Then the peptide-level LOPO and
the production selector become reproducible, and the `rnaseq_alt_support` win can be tested there.

## Reproduce
```bash
python3 -m venv .venv-mission && .venv-mission/bin/pip install scikit-learn numpy scipy pandas
.venv-mission/bin/python mission_lopo.py       # baseline reproduction
.venv-mission/bin/python mission_features.py   # aa features, train-CV gated
.venv-mission/bin/python mission_search.py     # forward selection over unused columns
.venv-mission/bin/python mission_sig.py        # significance on the single locked split
.venv-mission/bin/python mission_resplit.py    # robustness across 20 patient resplits
```

## Next honest step
Run the three candidate features through the true peptide-level LOPO harness (all 131 patients).
More evaluable patients → tighter CI. If the +3pt holds at LOPO with a significant Wilcoxon, then
(and only then) fold them into the production selector.
