import re
import sys


#Branch lengths in a Newick string: the number after each ':' (support values and node names never follow a colon)
BRANCH_LENGTH = re.compile(r'(:\s*)([0-9]*\.?[0-9]+(?:[eE][-+]?[0-9]+)?)')

CALIBRATIONS = ("descent", "takeover")


#Generations per expected substitution per site under the takeover-based approximation that -s always used before
#--branch_calibration existed: (1 + 4Nv - 10.32 N^2 v^2) / v. It tends to 1/v when 4Nv is small.
def takeover_generations_per_substitution(population_size, mutation_rate):
    N, v = population_size, mutation_rate
    generations = ((1 + (4 * N * v)) - 10.32 * N * N * v * v) / v
    if generations <= 0:
        print("The takeover calibration is not defined at 4Nv = " + format(4 * N * mutation_rate, "g") +
              " (it needs 1 + 4Nv - 0.645 (4Nv)^2 > 0). Use --branch_calibration descent. Exiting.", file=sys.stderr)
        sys.exit(1)
    return generations


#Converts branch lengths from expected substitutions per site to the simulation's time units: generations for
#Wright-Fisher models (ticks_per_generation = 1) or ticks for non-WF models, which pass their generation time in ticks
#and their effective population size per generation (see utils/nonWFLifeCycle.py and readInput.process_input).
#
#mutation_rate is the total per-site rate of mutation away from a base (-v; with -m, the mean over bases).
#tree_length: if given, every branch is first multiplied by tree_length / (sum of all branch lengths), so the tree's
#    total length becomes tree_length substitutions per site. If None (default), the branch lengths are used as given.
#calibration: "descent" (default) converts with T / mu, the expected time for a line of descent to accumulate T
#    substitutions per site, which holds at any theta under neutrality. "takeover" uses
#    takeover_generations_per_substitution instead.
def substitutions_to_generations(tree_str, population_size, mutation_rate, ticks_per_generation = 1.0,
                                 tree_length = None, calibration = "descent"):
    tree_str = tree_str.strip().replace(" ", "")

    lengths = [float(m.group(2)) for m in BRANCH_LENGTH.finditer(tree_str)]
    if not lengths:
        print("Could not find any branch lengths in the tree. "
              "Ensure the tree has branch lengths in substitutions per site. Exiting.", file=sys.stderr)
        sys.exit(1)

    scale = 1.0
    if tree_length is not None:
        total = sum(lengths)
        if tree_length <= 0 or total <= 0:
            print("The desired tree length and the tree's own total branch length must both be positive. Exiting.",
                  file=sys.stderr)
            sys.exit(1)
        scale = tree_length / total

    if calibration == "descent":
        generations_per_substitution = 1.0 / mutation_rate
    elif calibration == "takeover":
        generations_per_substitution = takeover_generations_per_substitution(population_size, mutation_rate)
    else:
        print("Unknown branch calibration '" + str(calibration) + "' (use descent or takeover). Exiting.", file=sys.stderr)
        sys.exit(1)

    def to_generations(match):
        return match.group(1) + str(round(float(match.group(2)) * scale * generations_per_substitution * ticks_per_generation))
    return BRANCH_LENGTH.sub(to_generations, tree_str)
