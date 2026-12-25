# Would the 1991 test have found a real near group?

> **PROVISIONAL** (GAVO data). Rules: `prereg/phase0_mirzoyan_injection.md`. 200 simulated samples per row. Script: `src/mirzoyan_injection.py`.

| planted | found | ΔBIC | parallax | ≥ 15 stars | co-moving | not like field | listed near stars > 0.70 mas (median, 5–95%) |
|---|---|---|---|---|---|---|---|
| main: 22 of 22 near, depth 50 pc, 4 km/s | **62.0%** | 100% | 100% | 100% | 98% | 62% | 22 (22–22) |
| published spread: 22 near, depth 250 pc, 4 km/s | **20.5%** | 100% | 100% | 100% | 100% | 20% | 19 (16–21) |
| colder group: 22 near, 50 pc, 2 km/s | **99.5%** | 100% | 100% | 100% | 100% | 100% | 22 (22–22) |
| hotter group: 22 near, 50 pc, 6 km/s | **27.5%** | 100% | 100% | 100% | 94% | 28% | 22 (22–22) |
| 18 of 22 near, 50 pc, 4 km/s | **46.0%** | 100% | 100% | 100% | 98% | 46% | 18 (18–18) |
| 15 of 22 near, 50 pc, 4 km/s | **45.5%** | 100% | 100% | 100% | 96% | 46% | 15 (15–16) |
| 11 of 22 near, 50 pc, 4 km/s | **0.0%** | 100% | 98% | 4% | 83% | 30% | 11 (11–12) |
| no near group | **0.0%** | 86% | 0% | 25% | 40% | 76% | 0 (0–1) |

- Mark 1, main case found in ≥ 90%: **FAIL**.
- Mark 2, false alarms ≤ 5%: **pass**.
- Direct count: 1 of 22 listed near stars are above 0.70 mas in the real data. With the published spread (250 pc), 0 of 200 simulated samples had that few; the smallest count was 15.
