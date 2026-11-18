"""DNA Sequence Pattern Analyzer - the four parts run as one pipeline.

    Part A  validation DFA + start-codon DFA   ("DNA Sequence Pattern Analyzer.py")
    Part B  component DFAs + combined e-NFA    (part_b.py)
    Part C  subset construction NFA -> DFA     (part_c.py)
    Part D  DFA minimisation + regex           (part_d.py)

Each part's own code is used unchanged; this file only wires them together.

    python3 analyzer.py                 # demo sequences
    python3 analyzer.py ATGATATTAG ...  # your own sequences
"""

import importlib.util
import os
import sys

import part_b
import part_c
import part_d

REGEX = "ATG(AT)+(TAA|TAG|TGA)"
DEMO = ["ATGATATTAG", "ATGATTAA", "ATGTAA", "ATGATXAA"]


def load_part_a():
    """Part A's filename has a space in it, so it needs the file loader.
    Its input() prompt sits under __main__, so importing it runs nothing."""
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                        "DNA Sequence Pattern Analyzer.py")
    spec = importlib.util.spec_from_file_location("part_a", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def to_part_c_nfa(nfa):
    """Part B's NFA (transitions keyed by (state, base)) -> Part C's Nfa."""
    out = part_c.Nfa()
    out.start = nfa.start
    out.all_states.add(nfa.start)
    for (state, base), targets in nfa.transitions.items():
        for target in targets:
            out.add_move(state, base, target)
    for state, targets in nfa.epsilon.items():
        for target in targets:
            out.add_epsilon(state, target)
    out.accept_states.update(nfa.finals)
    return out


def to_part_d_dfa(dfa):
    """Part C's Dfa -> Part D's DFA."""
    transitions = {(d, symbol): target
                   for d, row in dfa.table.items()
                   for symbol, target in row.items()}
    return part_d.DFA(dfa.table.keys(), part_c.ALPHABET, transitions,
                      dfa.start, dfa.accept_states)


def build_pipeline(verbose=True):
    """Parts B, C and D: combined NFA -> DFA -> minimised DFA."""
    nfa = to_part_c_nfa(part_b.build_nfa())
    dfa = part_c.subset_construction(nfa, verbose=verbose)
    minimal = to_part_d_dfa(dfa).minimize()
    return nfa, dfa, minimal


def accepts_minimal(minimal, sequence):
    state = minimal.start_state
    for base in sequence:
        state = minimal.transitions.get((state, base))
        if state is None:
            return False      # symbol outside {A,C,G,T}
    return state in minimal.accept_states


def main(argv):
    part_a = load_part_a()
    sequences = [s.strip().upper() for s in argv] or DEMO

    print("=" * 60)
    print("DNA SEQUENCE PATTERN ANALYZER - L = ATG (AT)^n {TAA|TAG|TGA}, n >= 1")
    print("=" * 60)

    print("\n--- PART B + C: combined NFA -> DFA (subset construction) ---")
    nfa, dfa, minimal = build_pipeline()
    print("\nDFA transition table (%d states):" % dfa.size())
    dfa.print_table()

    print("\n--- PART D: minimisation ---")
    print("States before minimisation: %d" % dfa.size())
    print("States after minimisation:  %d" % len(minimal.states))
    print("Equivalent regular expression: %s" % REGEX)

    for sequence in sequences:
        print("\n" + "=" * 60)
        print("SEQUENCE: %s" % part_c.show(sequence))
        print("=" * 60)

        print("\n--- PART A: validation + start codon ---")
        if not part_a.validate_dna(sequence):
            print("\nRESULT: INVALID SEQUENCE - not analysed further.")
            continue
        part_a.check_start_codon(sequence)

        print("\n--- PART B: NFA state sets ---")
        for label, states in zip(("start", *sequence), nfa_trace(nfa, sequence)):
            print("%5s -> %s" % (label, part_c.set_to_string(states)))

        print("\n--- RESULT ---")
        print("NFA (B)           : %s" % verdict(nfa.accepts(sequence)))
        print("DFA (C)           : %s" % verdict(dfa.accepts(sequence)))
        print("Minimised DFA (D) : %s" % verdict(accepts_minimal(minimal, sequence)))
    return 0


def nfa_trace(nfa, sequence):
    states = nfa.epsilon_closure({nfa.start})
    yield states
    for base in sequence:
        states = nfa.epsilon_closure(nfa.move(states, base))
        yield states


def verdict(accepted):
    return "ACCEPTED" if accepted else "REJECTED"


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
