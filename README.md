# Evidence-qualified boundaries of computational cancer reversion and perturbation transfer

**Research artifact | Phase I–II evidence package | 29 December 2026**

## Overview

This repository consolidates a multi-stage computational investigation of the limits of transcriptomic reference proximity, differentiation-associated molecular response, regulatory association, cross-context perturbation prediction and baseline-relative reliability. The scientific contribution is an evidence-qualified characterization of where these computational measurements are informative and where they cannot establish biological restoration. The retained outputs include negative findings, comparator results, adjudications and historical reproducibility records. This is not a clinical efficacy study, a demonstrated causal gene-regulatory network, or proof of a universally superior learning algorithm.

## Study design

| Component | Evaluation design | Scientific scope |
|---|---|---|
| Phase I: reference robustness | 44 reference definitions, five distance metrics; 3,960 configurations | Reference-dependent molecular proximity |
| Phase I: directional specificity | Donor-held-out signatures; signature-size and displacement controls | Differentiation-associated alignment, not physiological restoration |
| Phase I: resistance and proteomics | Four drug-resistance contrasts; author-processed protein summaries | Available-gene and descriptive orthogonal evidence |
| Phase II: molecular learning | Six organoid donors; supervised, unsupervised and neural comparisons | Held-out prediction and reconstruction |
| Phase II: regulatory modeling | Seven patient groups; recurrent association and abstract simulations | Association and model dynamics, not causal or longitudinal biology |
| Phase II: perturbations | Target-grouped evaluation; reporter data and K562/RPE1 | Conditional prediction and context transfer |
| Phase II: cross-context reliability | 193 development targets; 98 external HepG2 targets; nested target-grouped evaluation | Destination-supervised transfer and baseline-relative reliability |

## Principal quantitative results

| Source → destination | Targets | Destination mean RMSE | Fixed 50% RMSE | CRPL RMSE | Fixed deteriorations | CRPL deteriorations |
|---|---:|---:|---:|---:|---:|---:|
| K562 → K562 | 193 | 0.075073 | 0.074059 | 0.074611 | 98 (50.8%) | 11 (5.7%) |
| K562 → RPE1 | 193 | 0.124008 | 0.119662 | 0.120705 | 78 (40.4%) | 44 (22.8%) |
| RPE1 → K562 | 193 | 0.075073 | 0.074059 | 0.074521 | 98 (50.8%) | 12 (6.2%) |
| RPE1 → RPE1 | 193 | 0.124008 | 0.119662 | 0.121082 | 78 (40.4%) | 30 (15.5%) |
| K562 → HepG2 | 98 | 0.097510 | 0.094308 | 0.095432 | 45 (45.9%) | 16 (16.3%) |
| RPE1 → HepG2 | 98 | 0.097510 | 0.094308 | 0.097255 | 45 (45.9%) | 8 (8.2%) |

Fixed 50% shrinkage achieved lower observed mean target RMSE than CRPL in all six reported final conditions and is the strongest aggregate-accuracy comparator in the locked summaries. CRPL shows fewer strictly above-baseline targets than fixed shrinkage, partly because rejected predictions fall back to the baseline. These are retrospective, dependent contexts with conditional bootstrap intervals, not proof of calibrated harm prevention or universal superiority. The external HepG2 benchmark uses destination supervision and is not a CRC model or zero-shot transfer validation. See [full locked summary](review/final_evidence_lock/comparative_summary.csv), [target-level evidence archives](evidence/original_archives) and [claim register](review/final_evidence_lock/claim_register.csv).

## Repository layout

| Path | Contents |
|---|---|
| [review/](review/START_HERE.md) | Reviewer guide, claim register, decision ledger, final locks and integrity coverage |
| [code/](code/README.md) | Historical Colab notebooks by phase, retained archived scripts, notebook inventory |
| [data/](data/README.md) | Dataset accession registry and provenance/access guidance |
| [evidence/original_archives/](evidence/original_archives) | Immutable original Phase I and II archives, including target predictions and design matrices where retained |
| [results/](results/KEY_RESULTS.md) | Locked result comparison, extracted archived tables and replay outputs |
| [figures/](figures/README.md) | Three programmatic figure batches, original vector/raster formats and isolated illustration drafts |
| [references/](references) | Final bibliography, dataset citations, citation matrix and bibliography acquisition audit |
| [scripts/](scripts) | Standalone package checksum verification |

## Reproducibility and review

The earlier Phase II closure recorded 41 historical archive-inventory rows, 264 successful manifest checks, and 54 paired bootstrap replays. The present package additionally replayed 66/66 final comparator summary rows from archived target-level metrics (maximum absolute difference 5.55e-17). It matched **41/41** historical archive fingerprint rows (including nested files and byte-identical aliases) and **22/22** historical decision fingerprints. Read the [packaging audit](review/integrity/packaging_audit.json) and [historical fingerprint coverage](review/integrity/historical_archive_coverage.csv). These checks establish retained byte integrity and documented prediction-to-metric reproduction, not full upstream sequencing, model retraining, biological replication or causal validation. The end-to-end raw replay remains incomplete.

After extracting the ZIP, run from this directory:

```bash
python scripts/verify_package.py
python scripts/replay_final_summary.py
```

The second command independently aggregates the final archived target-level metrics and checks the locked summary rows, without re-fitting models. For historical notebook reproduction, inspect code/README.md first. Source-specific dependencies and acquisition steps are retained rather than replaced. Use the archived predictions for review before attempting expensive training.

## Data availability

Public GEO accessions, dataset roles and links are in [data/dataset_registry.csv](data/dataset_registry.csv); other source records are in [references/dataset_references.bib](references/dataset_references.bib) and the original protocols. The retained archive includes available source/derived artifacts, not a complete mirror of all raw sequencing files. Data access is subject to source terms.

## Complete archive and repository distribution

The complete, immutable 507-file research package is distributed as a private GitHub release asset. The main branch contains a browsable selection of documentation, code, and evidence tables. Download the release ZIP and extract it to access every original archive, full figure asset, and the complete checksum manifest. The ZIP is the authoritative preservation copy.

[Releases](https://github.com/mziarehman4353/cancer-reversion-evidence/releases) · SHA-256: `d6d3803248c6fb9bd106245647693538f03dee3d7a860b70711c7ab5cada76f0`.

Do not publicly upload protected or uncleared datasets. This repository is private pending source-by-source redistribution and author licensing review.

## Citation, funding, and disclosure

See [CITATION.md](CITATION.md). The authors report no project funding. Code authorship and contribution attribution, ethics/consent statements, publication metadata and licensing must be confirmed by the authors before submission; no author roles or DOI are invented. Generated concept illustrations are labeled drafts, not empirical microscopy or observed data.

## Claim boundary

Functional cancer reversion, clinically meaningful restoration, causal regulatory relationships, biological persistence and algorithmic novelty are not established. No fresh experiments are claimed by this package.
