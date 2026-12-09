#!/usr/bin/env python3
#A stand-in for the slimmer binary in SLiM-Tree's unit tests: it accepts the options the SLiMmer engine passes and
#writes the same files (state file version 2, takeover log, params.json), but simulates only a small neutral
#Wright-Fisher population of 2N copies with Jukes-Cantor mutation (selection options are read and ignored).
#Not a simulator for real use.

import sys, gzip, json
import numpy as np

NUCS = "ACGT"


def main(argv):
    if "--version" in argv:
        print("SLiMmer 1.7.1")
        return 0
    opts = {}
    flags = {"--neutral", "--diploid", "--quiet", "--state-gz", "--takeovers"}
    i = 0
    while i < len(argv):
        a = argv[i]
        if a in flags:
            opts[a] = True
            i += 1
        else:
            opts[a] = argv[i + 1]
            i += 2
    n = int(opts["--N"])
    gens = int(opts["--gens"]) + int(opts.get("--burnin-gens", 0))
    mu = float(opts.get("--mu", 1e-3))
    rng = np.random.default_rng(int(opts.get("--seed", 1)))

    if "--load-state" in opts:
        with gzip.open(opts["--load-state"], "rt") as f:
            lines = f.read().split("\n")
        fields = {l.split(" ", 1)[0]: l.split(" ", 1)[1] for l in lines[1:] if l and not l[0].isdigit()}
        k = int(fields["K"])
        start = [l for l in lines if l and l[0].isdigit()][:k]
        copies = []
        for l in start:
            c, s = l.split()
            copies += [s] * int(c)
        ancestral, fixed = fields["ancestral"], fields["fixed"]
        pop = np.array([[NUCS.index(b) for b in s] for s in copies], dtype=np.int8)
        pop = pop[rng.integers(0, len(pop), 2 * n)]
    else:
        with open(opts["--ancestral"]) as f:
            ancestral = "".join(l.strip() for l in f if not l.startswith(">"))
        fixed = ancestral
        pop = np.tile(np.array([NUCS.index(b) for b in ancestral], dtype=np.int8), (2 * n, 1))

    fixed = np.array([NUCS.index(b) for b in fixed], dtype=np.int8)
    log = []
    for g in range(1, gens + 1):
        pop = pop[rng.integers(0, 2 * n, 2 * n)]
        hits = rng.random(pop.shape) < mu
        if hits.any():
            pop[hits] = (pop[hits] + rng.integers(1, 4, hits.sum())) % 4
        if g % int(opts.get("--takeover-every", 1)):
            continue
        mono = (pop == pop[0]).all(axis=0)
        changed = np.where(mono & (pop[0] != fixed))[0]
        for p in changed:
            log.append((g, int(p), NUCS[fixed[p]], NUCS[pop[0][p]]))
            fixed[p] = pop[0][p]

    seqs, counts = np.unique(pop, axis=0, return_counts=True)
    prefix = opts["--save-state"]
    with gzip.open(prefix + "_lin0.state.gz", "wt") as f:
        f.write("#slimmer-state 2\nN %d codons %d generation %d\nmodel neutral\ncolumns %s\nancestral %s\nfixed %s\nK %d\n" %
                (n, len(ancestral) // 3, gens, " ".join(["0"] * (len(ancestral) // 3)), ancestral,
                 "".join(NUCS[b] for b in fixed), len(seqs)))
        for s, c in zip(seqs, counts):
            f.write("%d %s\n" % (c, "".join(NUCS[b] for b in s)))
    if "--takeover-log" in opts:
        with open(opts["--takeover-log"], "w") as f:
            f.write("generation\tposition\told\tnew\n")
            for g, p, o, nw in log:
                f.write("%d\t%d\t%s\t%s\n" % (g, p, o, nw))
    with open(opts["--out"] + ".params.json", "w") as f:
        json.dump({"fake": True, "N": n, "generations": gens}, f)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
