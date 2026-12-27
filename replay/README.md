# An Unconditional Bound for Full Coverage — Verification Archive

**Author:** Tuomas Peronvuo (Independent Researcher)
**Date:** 27 December 2026

## Quick Replay (Python 3.11+, standard library only)
```bash
sha256sum -c SHA256SUMS
python3 check_full.py > replay.txt && diff -u checks.txt replay.txt
python3 panel_census.py census > results.txt && diff -u census_crosscheck.txt results.txt
```

## Full C++ Census Regeneration (g++ C++17, OpenMP, libgmp-dev)
```bash
g++ -std=c++17 -O3 -march=native -fopenmp exhaust.cpp -lgmpxx -lgmp -o exhaust
g++ -std=c++17 -O3 -march=native -fopenmp verify_seven.cpp -o verify_seven
for h in 4 5 6 7; do ./exhaust "$h" > "h$h.raw" && diff -u "census/h$h.raw" "h$h.raw"; done
./verify_seven > histogram.txt && grep '^holes ' census/h7.raw | diff -u - histogram.txt
```
