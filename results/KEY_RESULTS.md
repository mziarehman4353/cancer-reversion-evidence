# Locked final comparison

| Source → destination | Targets | Destination mean RMSE | Fixed 50% RMSE | CRPL RMSE | Fixed deteriorations | CRPL deteriorations |
|---|---:|---:|---:|---:|---:|---:|
| K562 → K562 | 193 | 0.075073 | 0.074059 | 0.074611 | 98 (50.8%) | 11 (5.7%) |
| K562 → RPE1 | 193 | 0.124008 | 0.119662 | 0.120705 | 78 (40.4%) | 44 (22.8%) |
| RPE1 → K562 | 193 | 0.075073 | 0.074059 | 0.074521 | 98 (50.8%) | 12 (6.2%) |
| RPE1 → RPE1 | 193 | 0.124008 | 0.119662 | 0.121082 | 78 (40.4%) | 30 (15.5%) |
| K562 → HepG2 | 98 | 0.097510 | 0.094308 | 0.095432 | 45 (45.9%) | 16 (16.3%) |
| RPE1 → HepG2 | 98 | 0.097510 | 0.094308 | 0.097255 | 45 (45.9%) | 8 (8.2%) |

Values are from the final evidence lock, not freshly trained models. RMSE is averaged across target-level RMSE. Deterioration means strictly higher target RMSE than the destination-mean baseline; fallback ties are not deterioration. The six contexts reuse destinations and targets and are not six independent experiments. HepG2 is destination-supervised, not zero-shot.
