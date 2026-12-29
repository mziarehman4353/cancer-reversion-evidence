# Reviewer navigation

1. Read the repository README for scope, result trade-off and boundaries.
2. Review [claim register](final_evidence_lock/claim_register.csv), [final integration status](final_evidence_lock/status.json), and [Phase I audit](phase_I/independent_audit.json).
3. Inspect [key results](../results/KEY_RESULTS.md), [full comparative summary](final_evidence_lock/comparative_summary.csv) and [bootstrap replay](final_evidence_lock/bootstrap_replay.csv).
4. Trace claims to [historical archive coverage](integrity/historical_archive_coverage.csv) and [archive index](integrity/archive_index.csv). A location such as archive.zip!nested.zip!file identifies a nested path. Original ZIP bytes are retained; individual tables are exposed for review.
5. Check [decision coverage](integrity/historical_decision_coverage.csv), [decision records](decision_records), [manifest replay](final_evidence_lock/manifest_replay.csv), and [packaging audit](integrity/packaging_audit.json).
6. Follow code/notebooks by milestone, data/dataset_registry.csv, and figures/programmatic.

Current packaging recovered 41/41 historical archive-inventory rows by SHA-256 (nested archives included) and 22/22 decision-inventory rows by SHA-256. Duplicate archive inventory entries can refer to identical bytes. The historical final audit reports 264 manifest checks and 54 paired bootstrap comparisons; this package rechecks retained archive bytes, not raw experiments. The original lock permits bounded empirical drafting only; novelty and functional efficacy remain unsupported.

Run `python scripts/replay_final_summary.py` from the repository root to re-aggregate the final comparator summaries from their archived target-level metrics. This is not a new prediction-to-metric or bootstrap replay.
