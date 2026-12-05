import unittest
import sys
import io
import re
import random
from contextlib import redirect_stderr
from utils import convertTree


class testConvertTree(unittest.TestCase):

    def test_single_branch(self):
        # A tree with one branch; after conversion the branch should be a positive integer
        result = convertTree.substitutions_to_generations("(A:0.5);", 100, 2.5e-6)
        # Extract the number from the result
        import re
        nums = re.findall(r'\d+', result)
        self.assertEqual(len(nums), 1)
        self.assertGreater(int(nums[0]), 0)

    def test_result_is_integers(self):
        # All branch lengths must be integers (no decimal points) after conversion
        result = convertTree.substitutions_to_generations("(A:0.1,B:0.2)C:0.3;", 100, 2.5e-6)
        import re
        self.assertFalse(re.search(r'\d+\.\d+', result), "Branch lengths should be integers after conversion")

    def test_proportions_preserved(self):
        # Branch of length 0.2 should be exactly twice the length of 0.1
        result = convertTree.substitutions_to_generations("(A:0.1,B:0.2);", 500, 1e-6)
        import re
        nums = [int(x) for x in re.findall(r'\d+', result)]
        self.assertEqual(len(nums), 2)
        # Allow ±1 rounding error
        self.assertAlmostEqual(nums[1] / nums[0], 2.0, delta=0.1)

    def test_descent_is_T_over_mu(self):
        # Default calibration: a branch of T substitutions per site lasts T/mu generations, whatever N is
        lengths = lambda s: [int(x) for x in re.findall(r':(\d+)', s)]
        self.assertEqual(lengths(convertTree.substitutions_to_generations("(A:0.1,B:0.25);", 100, 1e-4)), [1000, 2500])
        self.assertEqual(lengths(convertTree.substitutions_to_generations("(A:0.1,B:0.25);", 10000, 1e-4)), [1000, 2500])
        self.assertEqual(lengths(convertTree.substitutions_to_generations("(A:1.5);", 100, 2.5e-6)), [600000])

    def test_tree_scale_is_kept(self):
        # Without tree_length the tree's own scale is used: doubling every branch doubles every converted branch
        lengths = lambda s: [int(x) for x in re.findall(r':(\d+)', s)]
        r1 = lengths(convertTree.substitutions_to_generations("((A:0.1,B:0.2):0.05,C:0.3);", 100, 1e-4))
        r2 = lengths(convertTree.substitutions_to_generations("((A:0.2,B:0.4):0.1,C:0.6);", 100, 1e-4))
        self.assertEqual([2 * x for x in r1], r2)

    def test_tree_length_rescales_total(self):
        # With tree_length the branch lengths are first rescaled to sum to tree_length, keeping their proportions
        result = convertTree.substitutions_to_generations("((A:0.1,B:0.2):0.05,C:0.15);", 100, 1e-3, tree_length = 2.0)
        self.assertEqual([int(x) for x in re.findall(r':(\d+)', result)], [400, 800, 200, 600])

    def test_takeover_calibration(self):
        # Opt-in takeover calibration: T x (1 + 4Nv - 10.32 N^2 v^2) / v, longer with larger N
        N, v = 100, 1e-4
        expected = round(0.5 * ((1 + 4 * N * v) - 10.32 * N * N * v * v) / v)
        result = convertTree.substitutions_to_generations("(A:0.5);", N, v, calibration = "takeover")
        self.assertEqual(int(re.findall(r':(\d+)', result)[0]), expected)
        r1 = convertTree.substitutions_to_generations("(A:0.1,B:0.1);", 100, 2.5e-6, calibration = "takeover")
        r2 = convertTree.substitutions_to_generations("(A:0.1,B:0.1);", 10000, 2.5e-6, calibration = "takeover")
        self.assertGreater(sum(int(x) for x in re.findall(r':(\d+)', r2)), sum(int(x) for x in re.findall(r':(\d+)', r1)))
        # Undefined where 1 + 4Nv - 0.645 (4Nv)^2 <= 0
        with redirect_stderr(io.StringIO()):
            with self.assertRaises(SystemExit):
                convertTree.substitutions_to_generations("(A:0.5);", 1000, 1e-3, calibration = "takeover")

    def test_reproduces_previous_conversion(self):
        # tree_length = 10 with the takeover calibration gives what -s produced before (rescale to 30, then x Tbfix/3)
        def previous(tree_str, N, v):
            numbers = [float(x) for x in re.findall(r'\d+\.\d+', tree_str)]
            total = sum(numbers)
            tree_str = re.sub(r'\d+\.\d+', lambda m: str(float(m.group()) * (30 / total)), tree_str)
            Tbfix = ((1 + (4 * N * v)) - 10.32 * N * N * v * v) / v
            return re.sub(r'\d+\.\d+', lambda m: str(round(float(m.group()) * (Tbfix / 3))), tree_str)
        rng = random.Random(1)
        for trial in range(300):
            n_tips = rng.randint(2, 25)
            nodes = ["T" + str(i) for i in range(n_tips)]
            while len(nodes) > 1:
                a, b = rng.sample(range(len(nodes)), 2)
                x, y = nodes[a], nodes[b]
                nodes = [nd for i, nd in enumerate(nodes) if i not in (a, b)]
                nodes.append("(" + x + ":" + repr(rng.uniform(0.001, 2.0)) + "," + y + ":" + repr(rng.uniform(0.001, 2.0)) + ")")
            tree = nodes[0] + ";"
            N = rng.choice([50, 100, 1000])
            v = rng.choice([2.5e-6, 1e-4, 1.5e-3]) * 100 / N
            self.assertEqual(convertTree.substitutions_to_generations(tree, N, v, tree_length = 10, calibration = "takeover"),
                             previous(tree, N, v))

    def test_integer_and_exponent_branch_lengths(self):
        # Every branch length after a colon is converted, including integers and scientific notation
        result = convertTree.substitutions_to_generations("(A:1,B:5e-1,C:2.5E-01);", 100, 1e-3)
        self.assertEqual([int(x) for x in re.findall(r':(\d+)', result)], [1000, 500, 250])

    def test_support_values_untouched(self):
        # Support values and internal node names are not branch lengths
        result = convertTree.substitutions_to_generations("((A:0.1,B:0.2)95:0.3,C:0.4)X;", 100, 1e-3)
        self.assertEqual(result, "((A:100,B:200)95:300,C:400)X;")

    def test_newick_structure_preserved(self):
        # Parentheses, commas, semicolons, and leaf names must be unchanged
        result = convertTree.substitutions_to_generations("(A:0.1,B:0.2)C:0.3;", 100, 2.5e-6)
        self.assertIn("(", result)
        self.assertIn(",", result)
        self.assertIn(";", result)
        self.assertIn("A:", result)
        self.assertIn("B:", result)
        self.assertIn("C:", result)

    def test_no_branch_lengths_exits(self):
        # A tree with no branch lengths should print an error and exit
        with redirect_stderr(io.StringIO()) as serr:
            with self.assertRaises(SystemExit) as cm:
                convertTree.substitutions_to_generations("(A,B);", 100, 2.5e-6)
        self.assertEqual(cm.exception.code, 1)
        self.assertIn("branch lengths", serr.getvalue())


if __name__ == '__main__':
    unittest.main()


class testConvertTreeNonWF(unittest.TestCase):
    # Non-WF branch lengths are in ticks: the conversion takes the generation time in ticks
    def test_ticks_per_generation_scales_branch_lengths(self):
        gens = convertTree.substitutions_to_generations("(A:0.1,B:0.2)C:0.3;", 100, 2.5e-6)
        ticks = convertTree.substitutions_to_generations("(A:0.1,B:0.2)C:0.3;", 100, 2.5e-6, ticks_per_generation = 2.0)
        lengths = lambda s: [int(x) for x in re.findall(r':(\d+)', s)]
        for g, t in zip(lengths(gens), lengths(ticks)):
            self.assertLessEqual(abs(t - 2 * g), 1)
