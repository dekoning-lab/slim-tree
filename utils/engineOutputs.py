#SLiM-Tree's output files for a branch run by the SLiMmer engine, written from the branch's state file and takeover
#log in the same formats and folders as the Eidos code in utils/writeSLiM.py:
#  nuc_FASTA/<clade>_nuc.fasta, aa_FASTA/<clade>_aa.fasta   tip samples (-k n or all), or nuc.fasta and AA.fasta (consensus)
#  substitutionCountingOutput/<clade>_num_subs.txt        -c: every takeover on the branch
#  selectionCalculationOutput/<clade>_dNdS.txt            -S: takeovers in DNDS_CODONS, stops skipped, with denominators
#  selectionCalculationOutput/<clade>_descent_dNdS.tsv   --dnds_method descent or both: branch changes in mean counts
#  polymorphicSites/<clade>_polymorphisms.txt, _fixed_sites.txt   -P
#
#Run as a script with a branch file (slimmerRuns/POP.branch.json) to write that branch's files: the HPC jobs do this.

import os, sys, gzip, json, math, csv
import numpy as np

NUCS = "ACGT"
GENETIC_CODE = {}
_aa = "KNKNTTTTRSRSIIMIQHQHPPPPRRRRLLLLEDEDAAAAGGGGVVVVXYXYSSSSXCWCLFLF"
for _i in range(64):
    GENETIC_CODE[NUCS[_i // 16] + NUCS[(_i // 4) % 4] + NUCS[_i % 4]] = _aa[_i]


def translate(seq):
    return "".join(GENETIC_CODE[seq[i:i + 3]] for i in range(0, len(seq) - 2, 3))


#How Eidos prints a float in paste() and writeFile(): six significant digits, and always a decimal point in the
#mantissa (1.0, 0.0, 1.0e-07)
def eidos_float(x):
    x = float(x)
    if x != x:
        return "NAN"
    if x in (float("inf"), float("-inf")):
        return "INF" if x > 0 else "-INF"
    s = "%.6g" % x
    mantissa, e, exponent = s.partition("e")
    if "." not in mantissa:
        mantissa += ".0"
    return mantissa + e + exponent


#A state file (versions 1-3, plain or gzip, ignoring v3 history fields): returns a dict with N, codons, generation, ancestral, fixed (None in
#version 1), columns and clones (list of (count, sequence))
def read_state(path):
    opener = gzip.open if path.endswith(".gz") else open
    st = {"fixed": None, "columns": None, "clones": []}
    with opener(path, "rt") as f:
        header = f.readline()
        if not header.startswith("#slimmer-state") and not header.startswith("#clonewf-state"):
            raise ValueError(path + ": not a SLiMmer state file")
        st["version"] = int(header.split()[1]) if len(header.split()) > 1 else 1
        k = None
        for line in f:
            parts = line.split()
            if not parts:
                continue
            tag = parts[0]
            if k is None:
                if tag == "N":
                    st["N"] = int(parts[1]); st["codons"] = int(parts[3]); st["generation"] = int(parts[5])
                elif tag in ("columns", "profiles"):
                    st["columns"] = [int(v) for v in parts[1:]]
                elif tag == "model":
                    st["model"] = parts[1]
                elif tag == "ancestral":
                    st["ancestral"] = parts[1]
                elif tag == "fixed":
                    st["fixed"] = parts[1]
                elif tag == "K":
                    k = int(parts[1])
            else:
                st["clones"].append((int(parts[0]), parts[1]))
    if k is None or len(st["clones"]) != k:
        raise ValueError(path + ": incomplete state file")
    return st


#A takeover log: list of (generation, position, old base, new base)
def read_takeover_log(path):
    events = []
    with open(path) as f:
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 4 or parts[0] == "generation":
                continue
            events.append((int(parts[0]), int(parts[1]), parts[2], parts[3]))
    return events


def read_fasta_sequence(path):
    with open(path) as f:
        return "".join(line.strip() for line in f if not line.startswith(">"))


#SLiM-Tree's dN/dS rule on a takeover log. Within each generation, a takeover at a counted codon is classified by the
#fixed codon before that generation's takeovers and the fixed codon after all of them; changes to or from a stop are
#skipped. Replay all events to carry the fixed sequence through any uncounted burn-in.
def classify_takeovers(start_fixed, events, counted, burn_in=0):
    fixed = list(start_fixed)
    num_subs = dn = ds = 0
    subs = []
    i = 0
    while i < len(events):
        gen = events[i][0]
        j = i
        while j < len(events) and events[j][0] == gen:
            j += 1
        block = sorted(events[i:j], key=lambda e: e[1])
        before = fixed[:]
        for _, pos, old, new in block:
            if fixed[pos] != old:
                raise ValueError("takeover log does not match the fixed sequence at position " + str(pos) +
                                 " in generation " + str(gen))
            fixed[pos] = new
        i = j
        if gen <= burn_in:
            continue
        num_subs += len(block)
        for _, pos, _, _ in block:
            codon = pos // 3
            if not counted[codon]:
                continue
            old_aa = GENETIC_CODE["".join(before[3 * codon:3 * codon + 3])]
            new_aa = GENETIC_CODE["".join(fixed[3 * codon:3 * codon + 3])]
            if old_aa != "X" and new_aa != "X":
                if old_aa == new_aa:
                    ds += 1
                else:
                    dn += 1
                subs.append(str(codon) + old_aa + ":" + new_aa)
    return num_subs, dn, ds, subs, "".join(fixed)


#Every copy of the population, in a random order (copies 2i and 2i + 1 are individual i)
def expand_copies(state, rng):
    copies = []
    for count, seq in state["clones"]:
        copies += [seq] * count
    order = rng.permutation(len(copies))
    return [copies[i] for i in order]


def append_line(path, text):
    with open(path, "a") as f:
        f.write(text + "\n")


def write_terminal_fasta(spec, copies):
    clade = spec["clade_name"]
    k = spec["sample_size"]
    if k == "consensus":
        length = len(copies[0])
        counts = np.zeros((length, 4), dtype=np.int64)
        index = {b: i for i, b in enumerate(NUCS)}
        for seq in set(copies):
            n = copies.count(seq)
            counts[np.arange(length), [index[b] for b in seq]] += n
        consensus = "".join(NUCS[i] for i in np.argmax(counts, axis=1))   #ties go to A, C, G, T in that order (whichMax)
        append_line(os.path.join(spec["nuc_dir"], "nuc.fasta"), ">" + clade + ": \n" + consensus)
        append_line(os.path.join(spec["aa_dir"], "AA.fasta"), ">" + clade + ": \n" + translate(consensus))
        return
    if k == "all":
        chosen = list(range(len(copies)))
    else:
        chosen = list(range(min(int(k), len(copies))))   #copies are already in random order: a sample without replacement
    nuc_path = os.path.join(spec["nuc_dir"], clade + "_nuc.fasta")
    aa_path = os.path.join(spec["aa_dir"], clade + "_aa.fasta")
    with open(nuc_path, "a") as nf, open(aa_path, "a") as af:
        for c in chosen:
            label = "Individual<" + spec["pop_name"] + ":i" + str(c // 2) + ">"
            nf.write(">" + label + ", " + clade + ": \n" + copies[c] + "\n")
            af.write(">" + label + ", " + clade + ": \n" + translate(copies[c]) + "\n")


def write_polymorphisms(spec, copies):
    aa_seqs = [translate(s) for s in copies]
    length = len(aa_seqs[0])
    poly = []
    fixed = []
    for a in range(length):
        seen = {}
        for s in aa_seqs:
            seen[s[a]] = seen.get(s[a], 0) + 1   #dicts keep first-seen order, as unique() does
        if len(seen) > 1:
            poly.append(str(a) + ": " + "".join(p + ": " + eidos_float(c / len(aa_seqs)) + " " for p, c in seen.items()) + "\n")
        else:
            fixed.append(str(a) + ": " + next(iter(seen)) + "\n")
    clade = spec["clade_name"]
    with open(os.path.join(spec["poly_dir"], clade + "_polymorphisms.txt"), "w") as f:
        f.write("".join(poly) + "\n")
    with open(os.path.join(spec["poly_dir"], clade + "_fixed_sites.txt"), "w") as f:
        f.write("".join(fixed) + "\n")


#The fixed sequence a branch starts from: the parent's saved fixed line, or the root sequence
#The fixed sequence the branch's takeover log starts from: the parent's saved fixed line, the ancestral sequence for a
#monomorphic root, and for a scaled-start root (--slimmer_start scaled) the small population's fixed line at scale-up,
#which SLiMmer records in params.json as lineage_info[0].start_fixed
def starting_fixed(spec):
    if spec["parent_state"] is None:
        if spec.get("params_file") and os.path.exists(spec["params_file"]):
            with open(spec["params_file"]) as f:
                info = json.load(f).get("lineage_info") or [{}]
            if info[0].get("start_fixed"):
                return info[0]["start_fixed"]
        return read_fasta_sequence(spec["ancestral_file"])
    parent = read_state(spec["parent_state"])
    return parent["fixed"] if parent["fixed"] is not None else parent["ancestral"]


#SLiMmer computes signed differences of copy-weighted means over --gens, from the end of the burn-in.
#Use the same site denominators as for the takeover log, including any clade-specific changes.
def write_descent(spec):
    with open(spec["params_file"]) as f:
        params = json.load(f)
    info = params.get("lineage_info")
    if (params.get("divergence_state") is not True or not isinstance(info, list) or len(info) != 1
            or not isinstance(info[0], dict)):
        raise ValueError(spec["pop_name"] + ": expected one SLiMmer lineage with --divergence-state")
    li = info[0]
    for field in ("Dn", "Ds", "Dn_start", "Ds_start"):
        if type(li.get(field)) not in (int, float) or not math.isfinite(li[field]):
            raise ValueError(spec["pop_name"] + ": missing or invalid descent value " + field)

    n, s = spec["dn_denom"], spec["ds_denom"]
    dn = li["Dn"] / n if n else None
    ds = li["Ds"] / s if s else None
    omega = dn / ds if dn is not None and dn >= 0 and ds is not None and ds > 0 else None
    path = os.path.join(spec["selection_dir"], spec["clade_name"] + "_descent_dNdS.tsv")
    with open(path, "w", newline="") as f:
        writer = csv.writer(f, delimiter="\t", lineterminator="\n")
        writer.writerow(["clade", "generations", "Dn_start", "Ds_start", "Dn", "Ds", "N_sites", "S_sites", "dN", "dS", "omega"])
        row = [spec["clade_name"], spec["generations"] - spec.get("burn_in", 0), li["Dn_start"], li["Ds_start"],
               li["Dn"], li["Ds"], n, s, dn, ds, omega]
        writer.writerow(["NA" if x is None else x for x in row])


def write_branch_outputs(spec):
    state = read_state(spec["state"])
    rng = np.random.default_rng(spec["seed"])
    copies = expand_copies(state, rng)
    clade = spec["clade_name"]

    if spec["terminal"]:
        write_terminal_fasta(spec, copies)

    #Older branch JSON files implicitly request takeovers for -S.
    method = spec.get("dnds_method", "takeover")
    if spec["calculate_selection"] and method in ("descent", "both"):
        if state["version"] != 3:
            raise ValueError(spec["pop_name"] + ": descent counting requires a version 3 state")
        write_descent(spec)

    takeover_dnds = spec["calculate_selection"] and method in ("takeover", "both")
    if spec["count_subs"] or takeover_dnds:
        with open(spec["counted_codons_file"]) as f:
            counted = [int(v) for v in f.read().split()]
        events = read_takeover_log(spec["takeover_log"])
        num_subs, dn, ds, subs, end_fixed = classify_takeovers(starting_fixed(spec), events, counted, spec.get("burn_in", 0))
        if state["fixed"] is not None and end_fixed != state["fixed"]:
            raise ValueError(spec["pop_name"] + ": replaying the takeover log does not give the saved fixed sequence")
        if spec["count_subs"]:
            with open(os.path.join(spec["subs_dir"], clade + "_num_subs.txt"), "w") as f:
                f.write(str(num_subs) + "\n")
        if takeover_dnds:
            dn_denom, ds_denom = spec["dn_denom"], spec["ds_denom"]
            text = ("dN: " + str(dn) + " / " + str(dn_denom) + " = " + eidos_float(dn / dn_denom if dn_denom else float("nan")) +
                    "\ndS: " + str(ds) + " / " + str(ds_denom) + " = " + eidos_float(ds / ds_denom if ds_denom else float("nan")) +
                    "\n\nSubstitutions:" + "".join("\n" + s for s in subs))
            with open(os.path.join(spec["selection_dir"], clade + "_dNdS.txt"), "w") as f:
                f.write(text + "\n")

    if spec["polymorphisms"]:
        write_polymorphisms(spec, copies)


if __name__ == "__main__":
    if len(sys.argv) != 2:
        print("usage: engineOutputs.py POP.branch.json", file=sys.stderr)
        sys.exit(2)
    with open(sys.argv[1]) as f:
        write_branch_outputs(json.load(f))
