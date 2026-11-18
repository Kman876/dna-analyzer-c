"""Part B: component DFAs and the combined DNA pattern epsilon-NFA."""

import sys
from collections import defaultdict
from dataclasses import dataclass

ALPHABET = "ACGT"
TRAP = -1


@dataclass
class ComponentDFA:
    start: int
    final: int
    transitions: dict

    def accepts(self, sequence):
        state = self.start
        for base in sequence:
            state = self.transitions.get((state, base), TRAP)
        return state == self.final


def codon_dfa(codon, start):
    final = start + len(codon)
    transitions = {
        (state, base): TRAP
        for state in range(start, final + 1)
        for base in ALPHABET
    }
    for offset, base in enumerate(codon):
        state = start + offset
        transitions[state, base] = state + 1
    return ComponentDFA(start, final, transitions)


START = codon_dfa("ATG", 0)
MOTIF = ComponentDFA(
    4, 6,
    {
        (4, "A"): 5, (4, "C"): TRAP, (4, "G"): TRAP, (4, "T"): TRAP,
        (5, "A"): TRAP, (5, "C"): TRAP, (5, "G"): TRAP, (5, "T"): 6,
        (6, "A"): 5, (6, "C"): TRAP, (6, "G"): TRAP, (6, "T"): TRAP,
    },
)
STOPS = {"TAA": codon_dfa("TAA", 7),
         "TAG": codon_dfa("TAG", 11),
         "TGA": codon_dfa("TGA", 15)}


@dataclass
class NFA:
    start: int
    finals: set
    transitions: dict
    epsilon: dict

    def epsilon_closure(self, states):
        closure = set(states)
        pending = list(closure)
        while pending:
            state = pending.pop()
            for target in self.epsilon.get(state, ()):
                if target not in closure:
                    closure.add(target)
                    pending.append(target)
        return closure

    def trace(self, sequence):
        states = self.epsilon_closure({self.start})
        yield states
        for base in sequence:
            targets = {
                target for state in states
                for target in self.transitions.get((state, base), ())
            }
            states = self.epsilon_closure(targets)
            yield states

    def accepts(self, sequence):
        for states in self.trace(sequence):
            pass
        return bool(states & self.finals)


def build_nfa():
    transitions = defaultdict(set)
    for component in (START, MOTIF, *STOPS.values()):
        for key, target in component.transitions.items():
            if target != TRAP:
                transitions[key].add(target)
    epsilon = {
        START.final: {MOTIF.start},
        MOTIF.final: {stop.start for stop in STOPS.values()},
    }
    return NFA(START.start, {stop.final for stop in STOPS.values()},
               dict(transitions), epsilon)


def check(label, actual, expected):
    if actual != expected:
        raise AssertionError(f"{label}: expected {expected}, got {actual}")
    print(f"{label:<32} {'ACCEPT' if actual else 'REJECT'}")


def run_checks(nfa):
    print("Component DFA checks")
    for sequence, expected in [("ATG", True), ("ATGA", False)]:
        check(f"Start / {sequence!r}", START.accepts(sequence), expected)
    for sequence in ("AT", "ATAT", "", "A", "ATA", "ATC"):
        check(f"Motif / {sequence!r}", MOTIF.accepts(sequence),
              sequence in {"AT", "ATAT"})
    for name, stop in STOPS.items():
        for sequence in (*STOPS, name + "A"):
            check(f"{name} / {sequence!r}", stop.accepts(sequence), sequence == name)

    print("\nCombined NFA checks")
    for sequence in ("ATGATTAA", "ATGATATTAG", "ATGATATATTGA"):
        check(repr(sequence), nfa.accepts(sequence), True)
    for sequence in ("", "ATGTAA", "ATGATTA", "ATGATTAAA", "CATGATTAA", "ATGACTAA", "ATGATXAA"):
        check(repr(sequence), nfa.accepts(sequence), False)


def main():
    nfa = build_nfa()
    sequences = sys.argv[1:]
    if not sequences:
        run_checks(nfa)
        sequences = ["ATGATATTAG"]

    for sequence in sequences:
        print(f"\nInput {sequence!r}")
        for label, states in zip(("start", *sequence), nfa.trace(sequence)):
            state_names = ", ".join(f"q{state}" for state in sorted(states))
            print(f"{label:>5} -> {{{state_names}}}")
        print("ACCEPT" if states & nfa.finals else "REJECT")


if __name__ == "__main__":
    main()
