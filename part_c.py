"""Member C - NFA to DFA conversion module.

Target language: L = ATG (AT)^n {TAA | TAG | TGA}, n >= 1

Python port of the original Java version (Nfa.java, CombinedNfa.java, Dfa.java,
SubsetConstruction.java, Main.java) - same algorithm, same printed output.
"""

import re
import sys

ALPHABET = "ACGT"


class Nfa:
    """Simple epsilon-NFA. States are just ints (q0, q1, ...)."""

    def __init__(self):
        self.start = 0
        self.accept_states = set()
        self.all_states = set()
        self.moves = {}       # state -> symbol -> set of next states
        self.epsilon = {}     # state -> states reachable with one epsilon step

    def add_move(self, frm, symbol, to):
        # the subset construction only follows A, C, G, T, so anything else would be silently lost
        if symbol not in ALPHABET:
            raise ValueError("symbol not in the alphabet: " + symbol)
        self.all_states.add(frm)
        self.all_states.add(to)
        self.moves.setdefault(frm, {}).setdefault(symbol, set()).add(to)

    def add_epsilon(self, frm, to):
        self.all_states.add(frm)
        self.all_states.add(to)
        self.epsilon.setdefault(frm, set()).add(to)

    def epsilon_closure(self, states):
        """Everything reachable from the given states using only epsilon moves
        (includes the states themselves)."""
        closure = set(states)
        stack = list(states)
        while stack:
            current = stack.pop()
            for s in self.epsilon.get(current, ()):
                if s not in closure:
                    closure.add(s)
                    stack.append(s)
        return closure

    def move(self, states, symbol):
        """States reachable from the set on one symbol (no epsilon here)."""
        result = set()
        for s in states:
            result |= self.moves.get(s, {}).get(symbol, set())
        return result

    def accepts(self, text):
        """Run the NFA directly, keeping track of every state we could be in."""
        current = self.epsilon_closure({self.start})
        for c in text:
            current = self.epsilon_closure(self.move(current, c))
        return bool(current & self.accept_states)


def set_to_string(states):
    if not states:
        return "{}"
    return "{" + ",".join("q%d" % q for q in sorted(states)) + "}"


class Dfa:
    """DFA produced by the subset construction.

    Each DFA state is numbered D0, D1, ... and remembers which NFA states it stands for.
    """

    ALPHABET = ALPHABET

    def __init__(self):
        self.start = 0
        self.accept_states = set()
        self.table = {}   # D-number -> symbol -> D-number
        self.label = {}   # D-number -> set of q's

    def add_transition(self, frm, symbol, to):
        self.table.setdefault(frm, {})[symbol] = to

    def accepts(self, text):
        current = self.start
        for c in text:
            nxt = self.table[current].get(c)
            if nxt is None:
                return False   # symbol not in the alphabet
            current = nxt
        return current in self.accept_states

    def size(self):
        return len(self.table)

    def name(self, d):
        return "X" if not self.label[d] else "D%d" % d

    def print_table(self):
        header = "%-6s %-26s" % ("State", "NFA states")
        header += "".join(" %-5s" % c for c in ALPHABET)
        print(header)

        for d in sorted(self.table):
            marker = ""
            if d == self.start:
                marker += "->"
            if d in self.accept_states:
                marker += "*"

            row = "%-6s %-26s" % (marker + self.name(d), set_to_string(self.label[d]))
            row += "".join(" %-5s" % self.name(self.table[d][c]) for c in ALPHABET)
            print(row)
        print("(-> start, * accepting, X = dead/trap state if there is one, its NFA set is {})")


def build_combined_nfa():
    """Stand-in for Member B's combined NFA so this part can be tested on its own.

    Part B's build_nfa() uses the same state numbering, so analyzer.py feeds B's NFA
    into the same subset construction.

      Start codon ATG : q0 -A-> q1 -T-> q2 -G-> q3
      Motif (AT)+     : q4 -A-> q5 -T-> q6,  q6 -A-> q5
      Stop TAA        : q7  -T-> q8  -A-> q9  -A-> q10
      Stop TAG        : q11 -T-> q12 -A-> q13 -G-> q14
      Stop TGA        : q15 -T-> q16 -G-> q17 -A-> q18

      epsilon: q3 -> q4,  q6 -> q7, q6 -> q11, q6 -> q15
      accepting: q10, q14, q18
    """
    nfa = Nfa()
    nfa.start = 0

    # start codon
    nfa.add_move(0, 'A', 1)
    nfa.add_move(1, 'T', 2)
    nfa.add_move(2, 'G', 3)

    # middle motif, one or more "AT"
    nfa.add_move(4, 'A', 5)
    nfa.add_move(5, 'T', 6)
    nfa.add_move(6, 'A', 5)

    # stop codons
    nfa.add_move(7, 'T', 8)
    nfa.add_move(8, 'A', 9)
    nfa.add_move(9, 'A', 10)

    nfa.add_move(11, 'T', 12)
    nfa.add_move(12, 'A', 13)
    nfa.add_move(13, 'G', 14)

    nfa.add_move(15, 'T', 16)
    nfa.add_move(16, 'G', 17)
    nfa.add_move(17, 'A', 18)

    # glue the pieces together
    nfa.add_epsilon(3, 4)
    nfa.add_epsilon(6, 7)
    nfa.add_epsilon(6, 11)
    nfa.add_epsilon(6, 15)

    nfa.accept_states.update({10, 14, 18})
    return nfa


def subset_construction(nfa, verbose=True):
    """NFA -> DFA using the powerset (subset) construction.

    Every DFA state stands for a set of NFA states. We start from the closure of
    the NFA start state and keep a queue of sets we still have to expand. To expand
    a set we follow each letter (move), then add the epsilon closure of the result.
    A result we haven't seen yet gets the next D number and goes on the queue.
    A DFA state is accepting if its set holds at least one NFA accepting state.
    """
    dfa = Dfa()

    seen = {}        # frozenset of NFA states -> D number
    worklist = []
    next_id = 0

    start_set = frozenset(nfa.epsilon_closure({nfa.start}))
    seen[start_set] = next_id
    dfa.label[next_id] = set(start_set)
    dfa.start = next_id
    next_id += 1
    worklist.append(start_set)
    if start_set & nfa.accept_states:
        dfa.accept_states.add(dfa.start)

    step = 1
    while worklist:
        current = worklist.pop(0)
        from_id = seen[current]
        if verbose:
            print("step %2d: expand %s = %s" % (step, dfa.name(from_id), set_to_string(current)))
        step += 1

        for symbol in ALPHABET:
            moved = nfa.move(current, symbol)
            next_set = frozenset(nfa.epsilon_closure(moved))

            to_id = seen.get(next_set)
            if to_id is None:
                to_id = next_id
                next_id += 1
                seen[next_set] = to_id
                dfa.label[to_id] = set(next_set)
                worklist.append(next_set)
                if next_set & nfa.accept_states:
                    dfa.accept_states.add(to_id)
            dfa.add_transition(from_id, symbol, to_id)

            # show the working, but skip the moves that fall into the trap state
            if verbose and next_set:
                print("         on %s: move = %s, closure = %s -> %s"
                      % (symbol, set_to_string(moved), set_to_string(next_set), dfa.name(to_id)))

    return dfa


PATTERN = re.compile("ATG(AT)+(TAA|TAG|TGA)")


def show(text):
    return "(empty)" if not text else text


def test(dfa, text, expected):
    result = dfa.accepts(text)
    print("  %-24s expected %-7s got %-7s %s"
          % (show(text), "ACCEPT" if expected else "REJECT",
             "ACCEPT" if result else "REJECT",
             "PASS" if result == expected else "FAIL"))
    return 0 if result == expected else 1


def check(dfa, text):
    # quick symbol check here - the real validation DFA is Member A's part
    if not re.fullmatch("[ACGT]*", text):
        print(text + " -> INVALID (only A, C, G, T allowed)")
        return 1
    print(show(text) + " -> " + ("ACCEPTED" if dfa.accepts(text) else "REJECTED"))
    return 0


def sweep(dfa, nfa, text, max_len, counts):
    """Compare the DFA with the NFA and with Python's regex for every string up to
    max_len. Iterative (the Java version recursed) to stay off the recursion limit.

    counts = [checked, accepted, mismatches]
    """
    stack = [text]
    while stack:
        s = stack.pop()
        by_dfa = dfa.accepts(s)
        by_nfa = nfa.accepts(s)
        by_regex = PATTERN.fullmatch(s) is not None
        counts[0] += 1
        if by_dfa:
            counts[1] += 1
        if by_dfa != by_nfa or by_dfa != by_regex:
            counts[2] += 1
            print("  mismatch: " + s)
        if len(s) < max_len:
            for c in ALPHABET:
                stack.append(s + c)


def main(argv):
    nfa = build_combined_nfa()
    print("Combined NFA has %d states, accepting %s"
          % (len(nfa.all_states), set_to_string(nfa.accept_states)))
    print()

    print("Running subset construction...")
    dfa = subset_construction(nfa)
    print()
    print("DFA transition table (%d states):" % dfa.size())
    dfa.print_table()
    print()

    # if strings were passed on the command line, just check those
    if argv:
        invalid = 0
        for s in argv:
            invalid += check(dfa, s.strip())
        return 1 if invalid > 0 else 0

    print("Test cases:")
    failed = 0
    failed += test(dfa, "ATGATTAA", True)
    failed += test(dfa, "ATGATATTAG", True)
    failed += test(dfa, "ATGATATATTGA", True)
    failed += test(dfa, "ATGTAA", False)          # n = 0, motif missing
    failed += test(dfa, "ATGATTA", False)         # stop codon cut off
    failed += test(dfa, "ATGATTAAA", False)       # extra symbol at the end
    failed += test(dfa, "CATGATTAA", False)       # extra symbol at the front (full match only)
    failed += test(dfa, "ATGCGATACGTTAGCTAATGCC", False)   # example from the brief
    failed += test(dfa, "", False)
    # the sweep below only reaches n = 1 and n = 2, so try longer ones here
    longer = "ATG" + "AT" * 7
    failed += test(dfa, longer + "TAA", True)
    failed += test(dfa, longer + "TGA", True)
    failed += test(dfa, longer + "TA", False)
    print("All test cases passed." if failed == 0 else "%d test case(s) FAILED." % failed)
    print()

    # compare the DFA with the NFA and with Python's regex for every string up to
    # length 10. This is a sanity check on small inputs, not a proof - the
    # proof is the subset construction itself.
    max_len = 10
    counts = [0, 0, 0]   # checked, accepted, mismatches
    sweep(dfa, nfa, "", max_len, counts)
    print("Checked %d strings over {A,C,G,T} up to length %d: %d accepted, %d mismatches "
          "(DFA vs NFA vs regex)." % (counts[0], max_len, counts[1], counts[2]))

    return 1 if (failed > 0 or counts[2] > 0) else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
