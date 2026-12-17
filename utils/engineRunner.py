#Runs the branches written by utils/writeSLiMmer.py. Local mode runs the root, starts each branch's children when it
#finishes (at most --jobs at once) and writes each branch's output files (utils/engineOutputs.py). HPC mode writes one
#Slurm script per branch, as writeSLiMHPC does for SLiM: each job runs SLiMmer, then the output step for its branch,
#then submits its children.

import os, sys, re, shlex, subprocess, time
from utils import engineOutputs

#Oldest SLiMmer with the options this engine uses (--site-columns, --gens, --takeover-log, state files version 2)
MIN_SLIMMER_VERSION = (1, 7, 0)
#--slimmer_start scaled with SLiM-Tree's fitness table needs this version
MIN_SLIMMER_VERSION_SCALED = (1, 7, 1)
#--divergence-state carries the nucleotide histories through branch boundaries
MIN_SLIMMER_VERSION_DESCENT = (1, 8, 0)


#The SLiMmer version as a tuple, or None if the binary cannot be run
def slimmer_version(binary):
    try:
        out = subprocess.run([binary, "--version"], capture_output=True, text=True, timeout=60)
    except (OSError, subprocess.SubprocessError):
        return None
    m = re.search(r"SLiMmer\s+(\d+)\.(\d+)\.(\d+)", out.stdout + out.stderr)
    return tuple(int(v) for v in m.groups()) if m else None


#Exit with a clear message unless the binary is a SLiMmer at or above MIN_SLIMMER_VERSION; returns the version string
def require_slimmer(binary, minimum = MIN_SLIMMER_VERSION):
    version = slimmer_version(binary)
    need = ".".join(str(v) for v in minimum)
    if version is None:
        print("--engine slimmer: cannot run \"" + binary + " --version\". Install SLiMmer " + need +
              " or later, or give its path with --slimmer. Exiting.", file=sys.stderr)
        sys.exit(1)
    if version < minimum:
        print("--engine slimmer needs SLiMmer " + need + " or later; \"" + binary + "\" is " +
              ".".join(str(v) for v in version) + ". Exiting.", file=sys.stderr)
        sys.exit(1)
    return ".".join(str(v) for v in version)


def run_local(specs, jobs = 1, progress = False):
    by_pop = {s["pop_name"]: s for s in specs}
    ready = [s["pop_name"] for s in specs if s["parent_pop_name"] is None]
    running = {}
    done_children = {s["pop_name"]: 0 for s in specs}
    finished = 0

    def start(pop):
        spec = by_pop[pop]
        log = open(spec["log_file"], "w")
        if progress:
            print("SLiMmer: starting " + spec["clade_name"] + " (" + pop + ", " + str(spec["generations"]) + " generations)", flush=True)
        proc = subprocess.Popen(spec["command"], stdout=log, stderr=subprocess.STDOUT)
        running[pop] = (proc, log)

    while ready or running:
        while ready and len(running) < max(1, int(jobs)):
            start(ready.pop(0))
        time.sleep(0.05)
        for pop in list(running):
            proc, log = running[pop]
            if proc.poll() is None:
                continue
            log.close()
            del running[pop]
            spec = by_pop[pop]
            if proc.returncode != 0:
                for other, (p, l) in running.items():
                    p.kill()
                    l.close()
                with open(spec["log_file"]) as f:
                    tail = f.read()[-4000:]
                print("SLiMmer failed on branch " + spec["clade_name"] + " (" + pop + "), exit code " + str(proc.returncode) +
                      ". Command: " + " ".join(shlex.quote(a) for a in spec["command"]) + "\n" + tail, file=sys.stderr)
                sys.exit(1)
            engineOutputs.write_branch_outputs(spec)
            finished += 1
            if progress:
                print("SLiMmer: finished " + spec["clade_name"] + " (" + str(finished) + " of " + str(len(specs)) + " branches)", flush=True)
            ready += spec["children"]
            #The parent's state is no longer needed once all its children have run and written their outputs
            parent = spec["parent_pop_name"]
            if parent is not None:
                done_children[parent] += 1
                if done_children[parent] == len(by_pop[parent]["children"]) and not spec["keep_states"]:
                    try:
                        os.remove(by_pop[parent]["state"])
                    except OSError:
                        pass


#One Slurm script per branch; returns the root's script
def write_hpc(specs, slimtree_dir):
    by_pop = {s["pop_name"]: s for s in specs}
    root = None
    outputs_script = os.path.join(slimtree_dir, "utils", "engineOutputs.py")
    for spec in specs:
        h = spec["hpc"]
        pop = spec["pop_name"]
        script = spec["spec_file"].replace(".branch.json", ".sh")
        lines = ["#!/bin/sh", "",
                 "#SBATCH -J SLiMmer_" + pop,
                 "#SBATCH -t " + str(h["time"]),
                 "#SBATCH -p " + str(h["partition"])]
        if h["memory"] is not None:
            lines.append("#SBATCH --mem=" + str(h["memory"]))
        lines += ["#SBATCH -o " + h["slurm_dir"] + "/" + pop + ".out",
                  "#SBATCH -e " + h["slurm_dir"] + "/" + pop + ".err",
                  "#SBATCH -n 1", "",
                  "set -e",
                  "cd " + shlex.quote(os.path.dirname(spec["spec_file"])),
                  " ".join(shlex.quote(a) for a in spec["command"]) + " > " + shlex.quote(spec["log_file"]) + " 2>&1",
                  "PYTHONPATH=" + shlex.quote(slimtree_dir) + " " + shlex.quote(sys.executable) + " " +
                  shlex.quote(outputs_script) + " " + shlex.quote(spec["spec_file"])]
        for child in spec["children"]:
            lines.append("sbatch " + shlex.quote(by_pop[child]["spec_file"].replace(".branch.json", ".sh")))
        with open(script, "w") as f:
            f.write("\n".join(lines) + "\n")
        if spec["parent_pop_name"] is None:
            root = script
    return root
