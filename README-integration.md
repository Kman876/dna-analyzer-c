# DNA Sequence Pattern Analyzer - all parts together

CIT3006 Theory of Computation. Language `L = ATG (AT)^n {TAA|TAG|TGA}`, n >= 1.
Python 3, standard library only.

| Part | File | What it does |
|---|---|---|
| A | `DNA Sequence Pattern Analyzer.py` | validation DFA + start-codon DFA |
| B | `part_b.py` (`README.md`, `diagrams/`) | component DFAs + combined e-NFA |
| C | `part_c.py` (`README-part-c.md`) | subset construction NFA -> DFA |
| D | `part_d.py` | DFA minimisation (table filling) |
| - | `analyzer.py` | runs A -> B -> C -> D as one pipeline |
| - | `test_analyzer.py` | cross-part tests |

```text
python3 analyzer.py ATGATATTAG     # full pipeline on one sequence
python3 analyzer.py                # demo sequences
python3 part_b.py                  # each part still runs on its own
python3 part_c.py
python3 part_d.py
python3 -m unittest test_analyzer  # ~35 s
```

Each member's module is used unchanged; `analyzer.py` only adapts between them
(Part B's `(state, base) -> set` transitions into Part C's `Nfa`, and Part C's `Dfa`
into Part D's `DFA`). Part C was written in Java and translated to Python so the
submission runs as one program.

Numbers from the current code: the combined NFA has 19 states, the subset construction
gives 13 DFA states, and minimisation reduces that to 11 (the three dead-end accepting
states D10, D11, D12 collapse into one).

`test_analyzer.py` checks every string over {A,C,G,T} up to length 10 (1,398,101 of them,
6 accepted) and requires Part B's NFA, Part C's DFA, Part D's minimised DFA and Python's
`re` to agree on all of them.
