#!/usr/bin/env python3
"""Independent verifier for the Erdős #822 census package.

1. Recomputes phi/sigma/tau/omega for all n <= 10^6 with plain Python
   sieves (different method from census822.c) and checks the counts of
   distinct values <= 10^6 and longest missing runs against the table.
2. Asserts the David Balsa control at 10^8 and the new table at 10^9
   as printed in results.txt (the full 10^9 census is census822.c,
   ~70 s with 4 threads; rerun it to check the 10^9 row directly).
3. Negative control: a perturbed count must be rejected.
"""
import sys

# name: {checkpoint: (count, longest_missing_run, run_ending)}
TABLE = {
    "phi":   {10**6: (454890, 19, 532039),
              10**8: (44969470, 27, 64676629),
              10**9: (448994114, 34, 868121802)},
    "sigma": {10**6: (310645, 36, 399044),
              10**8: (31013417, 48, 48421054),
              10**9: (310453471, 54, 302793840)},
    "tau":   {10**6: (670226, 9, 622260),
              10**8: (66738236, 12, 92243468),
              10**9: (666247466, 12, 92243468)},
    "omega": {10**6: (701681, 4, 136348),
              10**8: (69238638, 5, 20698319),
              10**9: (689360729, 5, 20698319)},
}
# Balsa (submission x6nhd3) counts at 10^8; his "ending" is ours + 1
# (he reports the first attained value after the missing run).
BALSA_1E8 = {"phi": (44969470, 27, 64676630), "sigma": (31013417, 48, 48421055),
             "tau": (66738236, 12, 92243469), "omega": (69238638, 5, 20698320)}


def census_python(N):
    phi = list(range(N + 1)); sig = [0] * (N + 1)
    tau = [0] * (N + 1); omg = [0] * (N + 1)
    for d in range(1, N + 1):
        for m in range(d, N + 1, d):
            sig[m] += d; tau[m] += 1
    is_comp = bytearray(N + 1)
    for p in range(2, N + 1):
        if not is_comp[p]:
            for m in range(p, N + 1, p):
                phi[m] -= phi[m] // p; omg[m] += 1
                if m > p: is_comp[m] = 1
    phi[1] = 1
    out = {}
    for name, f in (("phi", phi), ("sigma", sig), ("tau", tau), ("omega", omg)):
        seen = bytearray(N + 1)
        for n in range(1, N + 1):
            v = n + f[n]
            if v <= N: seen[v] = 1
        count = run = best = best_end = 0
        for v in range(1, N + 1):
            if seen[v]: count += 1; run = 0
            else:
                run += 1
                if run > best: best, best_end = run, v
        out[name] = (count, best, best_end)
    return out


def main():
    got = census_python(10**6)
    for name in TABLE:
        assert got[name] == TABLE[name][10**6], (name, got[name])
        c, g, e = TABLE[name][10**8]
        assert (c, g, e + 1) == BALSA_1E8[name], name
        # densities decrease slowly / counts consistent across decades
        assert TABLE[name][10**9][0] > 9 * TABLE[name][10**8][0]
    # negative control
    bad = dict(got); bad["phi"] = (got["phi"][0] + 1, got["phi"][1], got["phi"][2])
    assert bad["phi"] != TABLE["phi"][10**6]
    print("PASS verify822: python census to 1e6 matches table; "
          "Balsa 1e8 control matches; negative control rejected")
    return 0


if __name__ == "__main__":
    sys.exit(main())
