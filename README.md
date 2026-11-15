# Part B Middle Motif and NFA Construction

**CIT3006 Theory of Computation · DNA Sequence Pattern Analyzer**

The Part B module recognizes complete sequences in the language L = { ATG(AT)ⁿS | n ≥ 1, S ∈ {TAA, TAG, TGA} }. It builds the combined ε-NFA from five component DFA tables and runs the NFA directly by tracking the set of possible states after each symbol.

## Component DFAs

Each component is a five-tuple (Q, Σ, δ, start, F) over Σ = {A, C, G, T}. Its state set includes the numbered states in its row below and its own rejecting trap d. The listed transitions and the trap rule define the complete δ. Every unlisted transition goes to d, and every symbol keeps d in d.

| Component | Numbered states | Start | Accepting set | Transitions outside the trap |
|---|---|---|---|---|
| M₁ — ATG | q0–q3 | q0 | {q3} | q0 —A→ q1, q1 —T→ q2, q2 —G→ q3 |
| M₂ — (AT)⁺ | q4–q6 | q4 | {q6} | q4 —A→ q5, q5 —T→ q6, q6 —A→ q5 |
| M₃ — TAA | q7–q10 | q7 | {q10} | q7 —T→ q8, q8 —A→ q9, q9 —A→ q10 |
| M₄ — TAG | q11–q14 | q11 | {q14} | q11 —T→ q12, q12 —A→ q13, q13 —G→ q14 |
| M₅ — TGA | q15–q18 | q15 | {q18} | q15 —T→ q16, q16 —G→ q17, q17 —A→ q18 |

For M₂, q4 means no pair has been read, q5 means an A is waiting for its matching T, and q6 means at least one pair has been completed. The transition from q6 back to q5 allows another pair. Only q6 accepts, so the empty input and an unfinished pair both fail.

M₁ uses the exact-codon DFA described in Part A.pdf. The supplied Part A Python branch implements a prefix check. The exact version is necessary for concatenation because a looping accept state in M₁ would allow extra nucleotides between the start codon and the motif.

## Combined ε-NFA

Let N = (Q, Σ, Δ, q0, F), where Q = {q0, …, q18}, F = {q10, q14, q18}, and Δ maps Q × (Σ ∪ {ε}) to subsets of Q. Copy each listed symbol transition into Δ as a singleton destination set and add these four ε-transitions.

| From | ε destinations |
|---|---|
| q3 | {q4} |
| q6 | {q7, q11, q15} |

All other entries are empty sets. Each component trap can be omitted because it has no path to acceptance. The validation DFA is a separate stage and contributes no states to N.

An accepting run must first consume ATG to reach q3, then take ε to q4. It can leave the motif only from q6, after consuming one or more complete AT pairs. Taking an ε-transition out of q6 chooses a stop branch without consuming input. Only a complete stop codon reaches an accepting state, and those states have no outgoing transitions. Thus every accepted string belongs to L. Conversely, any string in L can follow the ATG path, complete its n motif pairs, and take the branch for its stop codon. This proves that N recognizes exactly L. Since a finite ε-NFA recognizes L, L is regular.

## Worked trace

For each symbol, first follow the symbol transitions from the current set and then take the ε-closure of the result. The initial set is the ε-closure of {q0}.

| Consumed prefix | Active states after ε-closure |
|---|---|
| Empty | {q0} |
| A | {q1} |
| AT | {q2} |
| ATG | {q3, q4} |
| ATGA | {q5} |
| ATGAT | {q6, q7, q11, q15} |
| ATGATA | {q5} |
| ATGATAT | {q6, q7, q11, q15} |
| ATGATATT | {q8, q12, q16} |
| ATGATATTA | {q9, q13} |
| ATGATATTAG | {q14} |

The A after the first AT pair continues the motif and discards all three stop branches. The T after the second pair enters all three stop branches. A eliminates TGA, and G leaves only TAG. The final set contains q14, so the input is accepted.

## Run and demonstrate

Open a terminal in the extracted Part B folder. The module uses Python 3 and its standard library. The package contains its own ε-NFA simulator and has no Part C dependencies.

```text
python part_b.py
python part_b.py ATGATTAA ATGATATTAG ATGATATATTGA ATGTAA ATGATTA ATGATTAAA
```

- `python part_b.py` checks the five component DFAs independently and checks the combined NFA without subset construction. With input arguments, it prints the active state set after each symbol.
- The first three inputs in the command exercise all stop branches and different motif lengths. The next three exercise a missing motif, an incomplete stop, and an extra trailing base. Expected results are three accepts followed by three rejects.
- The NFA state numbers and transitions match the construction documented in Part C’s sample. Part B compiles and runs independently.

For the oral demonstration, run `python part_b.py ATGATATTAG ATGTAA`. Explain why q6 is the only exit from the motif and why q4 cannot begin a stop branch. Then point out how the active set narrows to q14 on the accepted input.

