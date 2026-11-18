# Member C - NFA to DFA (subset construction)

Python 3, standard library only. Originally written in Java (Nfa.java, CombinedNfa.java,
Dfa.java, SubsetConstruction.java, Main.java) and translated to Python so the whole
group's submission runs as one program.

```text
python3 part_c.py                 # prints construction steps, table, tests, regex sweep
python3 part_c.py ATGATTAA ...    # check your own sequences
```

`build_combined_nfa()` in `part_c.py` is Part C's own copy of the combined NFA, so this
part runs standalone. It uses the same state numbering (q0-q18) as Member B's
`part_b.build_nfa()`, and `analyzer.py` feeds B's real NFA through the same
`subset_construction()`.

With that NFA the subset construction gives 13 DFA states (12 reachable plus the trap).
The three accepting states D10, D11 and D12 only lead to the dead state, so they are
equivalent and Member D's minimisation merges them.

The regex sweep in `main()` compares the DFA, the NFA and Python's `re` on every string
over {A,C,G,T} up to length 10 (1,398,101 strings). It is a sanity check on small inputs,
not a proof - the proof is the subset construction itself. `part_c.py` exits with status 1
if any test case fails or the sweep finds a mismatch.
