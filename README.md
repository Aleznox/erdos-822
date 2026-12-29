# Erdős #822 — exact census of n+φ(n), n+σ(n), n+τ(n), n+ω(n) values to 10^9

Erdős problem #822 asked whether {n + φ(n)} has positive lower density;
this was proved by Gabdullin–Iudelevich–Luca (2024), who also treated
n + τ(n) and n + ω(n); n + σ(n) is the analogous question noted on the
problem page. This package is a finite exact census extending the
previous one tenfold; it proves no density statement.

## Claim (verified computationally)

For each f in {φ, σ, τ, ω}, the number of distinct values ≤ 10^9 taken
by n + f(n) (n ≥ 1), and the longest run of missing integers in
[1, 10^9] with the last missing integer of that run, are:

| f | values ≤ 10^9 | density | longest missing run | ending at |
|---|---:|---:|---:|---:|
| φ | 448,994,114 | 0.448994114 | 34 | 868,121,802 |
| σ | 310,453,471 | 0.310453471 | 54 | 302,793,840 |
| τ | 666,247,466 | 0.666247466 | 12 | 92,243,468 |
| ω | 689,360,729 | 0.689360729 | 5 | 20,698,319 |

Checkpoint counts at 10^3, …, 10^9 are in `results.txt`, together with
FNV-1a hashes of the four value bitmaps. Scanning n ≤ 10^9 is complete
for values ≤ 10^9 since n + f(n) > n for φ, σ, τ and n + ω(n) ≥ n with
equality only at n = 1.

## Prior work and credit

David Balsa (submission x6nhd3, VERIFIED 2026-12-26, repository
davidbp87-droid/erdos-822-n-plus-phi-census-1e8) computed the same
census to 10^8: 44,969,470 / 31,013,417 / 66,738,236 / 69,238,638
values with longest missing runs 27 / 48 / 12 / 5. Our 10^8 checkpoint
reproduces all four counts and run lengths exactly (Balsa reports the
first attained value after each run, one more than our "ending at").
New here: the decade 10^8–10^9. Searches on 2026-12-29
(erdosproblemaday #822 submissions, web, GitHub) located no census
beyond 10^8. Density theorem: Gabdullin–Iudelevich–Luca (2024).

## Method and verification

`census822.c` (own code) factorises every n ≤ N by segmented sieving
(primes to √N, residual prime handled separately), computes
φ/σ/τ/ω exactly per block in parallel, and marks values in bitmaps.
Build and run:

    gcc -O3 -march=native -fopenmp -o census822 census822.c -lm
    ./census822 1000000000          # ~70 s, 4 threads, ~2 GB RAM
    ./census822 100000000           # Balsa control, ~6 s

A second run with different block size and thread count
(`./census822 1000000000 262144 2`) gave identical counts, runs and
bitmap hashes. `verify822.py` (stdlib only, ~5 s) recomputes the census
to 10^6 with independent Python sieves, checks the table and the Balsa
10^8 control, and rejects a perturbed count.

AI assistance (Claude, Anthropic) declared: code and computation were
produced with AI assistance; signed Aleznox.
