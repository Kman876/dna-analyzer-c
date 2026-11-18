"""Cross-part tests for the DNA Sequence Pattern Analyzer.

    python3 -m unittest test_analyzer -v

The real proof that the four parts compose is test_all_parts_agree: Part B's NFA,
Part C's DFA, Part D's minimised DFA and Python's regex must give the same answer
on every string over {A,C,G,T} up to length 10.
"""

import itertools
import re
import subprocess
import sys
import unittest

import analyzer
import part_b
import part_c

PATTERN = re.compile("ATG(AT)+(TAA|TAG|TGA)")
MAX_LEN = 10
IN_LANGUAGE = ["ATGATTAA", "ATGATATTAG", "ATGATATATTGA",
               "ATG" + "AT" * 7 + "TAA", "ATG" + "AT" * 7 + "TGA"]
NOT_IN_LANGUAGE = ["", "ATGTAA", "ATGATTA", "ATGATTAAA", "CATGATTAA",
                   "ATGACTAA", "ATGCGATACGTTAGCTAATGCC"]


def all_strings(max_len):
    for length in range(max_len + 1):
        for letters in itertools.product(part_c.ALPHABET, repeat=length):
            yield "".join(letters)


class TestPipeline(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.part_a = analyzer.load_part_a()
        cls.b_nfa = part_b.build_nfa()
        cls.nfa, cls.dfa, cls.minimal = analyzer.build_pipeline(verbose=False)
        # Part C's own stand-in NFA, built without Part B
        cls.c_nfa = part_c.build_combined_nfa()
        cls.c_dfa = part_c.subset_construction(cls.c_nfa, verbose=False)

    def test_part_b_nfa_matches_part_c_stand_in(self):
        """B's combined NFA and C's stand-in must be the same automaton."""
        self.assertEqual(self.b_nfa.start, self.c_nfa.start)
        self.assertEqual(set(self.b_nfa.finals), self.c_nfa.accept_states)
        self.assertEqual(self.nfa.moves, self.c_nfa.moves)
        self.assertEqual(self.nfa.epsilon, self.c_nfa.epsilon)

    def test_known_sequences(self):
        for sequence in IN_LANGUAGE:
            self.assertTrue(self.dfa.accepts(sequence), sequence)
        for sequence in NOT_IN_LANGUAGE:
            self.assertFalse(self.dfa.accepts(sequence), sequence)

    def test_minimisation_shrinks_and_preserves_language(self):
        self.assertLess(len(self.minimal.states), self.dfa.size())
        for sequence in IN_LANGUAGE:
            self.assertTrue(analyzer.accepts_minimal(self.minimal, sequence), sequence)
        for sequence in NOT_IN_LANGUAGE:
            self.assertFalse(analyzer.accepts_minimal(self.minimal, sequence), sequence)

    def test_all_parts_agree(self):
        """Every string up to length 10: B's NFA, C's DFA (from B and stand-alone),
        D's minimised DFA and the regex must agree."""
        accepted = 0
        checked = 0
        for sequence in all_strings(MAX_LEN):
            expected = PATTERN.fullmatch(sequence) is not None
            checked += 1
            accepted += expected
            self.assertEqual(self.b_nfa.accepts(sequence), expected, "B NFA: " + sequence)
            self.assertEqual(self.dfa.accepts(sequence), expected, "C DFA: " + sequence)
            self.assertEqual(self.c_dfa.accepts(sequence), expected, "C stand-alone: " + sequence)
            self.assertEqual(analyzer.accepts_minimal(self.minimal, sequence), expected,
                             "D minimal: " + sequence)
        self.assertEqual(checked, 1398101)
        self.assertEqual(accepted, 6)

    def test_part_a_validation(self):
        self.assertTrue(self.part_a.validate_dna("ATGATTAA"))
        self.assertFalse(self.part_a.validate_dna("ATGX"))

    def test_part_a_start_codon(self):
        self.assertTrue(self.part_a.check_start_codon("ATGATTAA"))
        self.assertFalse(self.part_a.check_start_codon("CATGATTAA"))


class TestEntryPoints(unittest.TestCase):
    def run_script(self, *args):
        result = subprocess.run([sys.executable, *args], capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stderr[-2000:])
        return result.stdout

    def test_part_b_runs(self):
        self.run_script("part_b.py")

    def test_part_c_runs(self):
        out = self.run_script("part_c.py")
        self.assertIn("All test cases passed.", out)
        self.assertIn("0 mismatches", out)

    def test_part_d_runs(self):
        self.run_script("part_d.py")

    def test_analyzer_runs(self):
        out = self.run_script("analyzer.py", "ATGATATTAG")
        self.assertIn("Minimised DFA (D) : ACCEPTED", out)


if __name__ == "__main__":
    unittest.main()
