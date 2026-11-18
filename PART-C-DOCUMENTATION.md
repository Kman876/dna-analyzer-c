# Part C — Subset Construction: ε-NFA to DFA

**CIT3006 Theory of Computation · DNA Sequence Pattern Analyzer**
Member C · `part_c.py`

---

## 1. What this part is responsible for

The group's target language is

```
L = { ATG (AT)^n S | n ≥ 1, S ∈ {TAA, TAG, TGA} }     over Σ = {A, C, G, T}
```

and the whole string must be in `L`. This is exact matching, not a substring search, which is why `CATGATTAA` and `ATGATTAAA` are both rejected even though each contains a word of `L`.

Part B hands over a combined ε-NFA that recognises `L`. An ε-NFA is convenient to build (you glue five small machines together with ε-arrows and you are done) but awkward to run: at every symbol you are tracking a *set* of possible states, and the ε-arrows mean you also have to chase moves that consume nothing. Part C removes that nondeterminism. It converts B's machine into an equivalent DFA, where every step is a single table lookup and the run is linear in the length of the input.

So the four parts form a chain, and mine is the hinge in the middle:

| Part | Input | Output |
|---|---|---|
| A | raw text | sequence validated over Σ, start codon checked |
| B | the language spec | combined ε-NFA `N`, 19 states |
| **C** | **`N`** | **equivalent DFA `M`, 13 states, no ε-moves** |
| D | `M` | minimal DFA, 11 states, plus the regular expression |

Two theory results sit underneath the chain. Rabin and Scott's theorem says every NFA has an equivalent DFA, so the conversion is always possible. Kleene's theorem says the same language has a regular expression, which is what Part D writes down at the end. Part C is the constructive half of the first one: it does not just assert that a DFA exists, it builds the thing.

---

## 2. Formal definitions

### 2.1 The input: Part B's combined ε-NFA

Using the 5-tuple from Topic 1, `N = (Q, Σ, Δ, q₀, F)` where

- `Q = {q0, q1, …, q18}`, 19 states
- `Σ = {A, C, G, T}`
- `Δ : Q × (Σ ∪ {ε}) → P(Q)` — note the powerset on the right, and that ε is allowed as an input
- `q₀ = q0`
- `F = {q10, q14, q18}`

The symbol transitions come from B's five component machines, and four ε-transitions join them:

| Component | States | Transitions |
|---|---|---|
| M₁ — `ATG` | q0–q3 | q0 —A→ q1 —T→ q2 —G→ q3 |
| M₂ — `(AT)⁺` | q4–q6 | q4 —A→ q5 —T→ q6, and q6 —A→ q5 |
| M₃ — `TAA` | q7–q10 | q7 —T→ q8 —A→ q9 —A→ q10 |
| M₄ — `TAG` | q11–q14 | q11 —T→ q12 —A→ q13 —G→ q14 |
| M₅ — `TGA` | q15–q18 | q15 —T→ q16 —G→ q17 —A→ q18 |

| From | ε-destinations | Why |
|---|---|---|
| q3 | {q4} | start codon finished, begin the motif |
| q6 | {q7, q11, q15} | a complete `AT` pair has been read, so any stop codon may begin |

Every entry of `Δ` not listed is the empty set. B's component traps are dropped: a trap has no path to an accepting state, so it contributes nothing to the language, and the construction in §3 regenerates the one trap the DFA actually needs.

### 2.2 The output: Part C's DFA

`M = (Q′, Σ, δ, D₀, F′)` where

- `Q′ = {D0, D1, …, D12}`, 13 states, each one standing for a **set** of `N`'s states
- `Σ = {A, C, G, T}`, unchanged — conversion never touches the alphabet
- `δ : Q′ × Σ → Q′`, total and single-valued. No powerset, no ε column
- `D₀ = D0`, the ε-closure of `{q0}`
- `F′ = {D10, D11, D12}`

The two δ signatures are the whole difference between the parts. `Δ` returns a set and accepts ε; `δ` returns exactly one state for every (state, symbol) pair, with no empty cells. That is the DFA rule from Topic 1, and honouring it is what forces the dead state into existence.

---

## 3. The algorithm

Two helper operations do the real work.

**ε-closure(S)** — every state reachable from the set `S` by ε-arrows alone, including the members of `S` themselves. `part_c.py` computes it with a stack: push everything in `S`, pop a state, push any ε-successor not already in the closure, repeat until the stack empties. The "not already in" test is what makes it terminate; without it, a cycle of ε-arrows would loop forever.

**move(S, a)** — the union of `Δ(q, a)` over every `q` in `S`. One symbol, no ε.

The construction then runs as a worklist:

1. `D₀ := ε-closure({q₀})`. Give it number 0 and put it on the worklist.
2. Take a set `T` off the worklist, with number `i`.
3. For each `a` in Σ in the fixed order A, C, G, T, compute `U := ε-closure(move(T, a))`.
4. If `U` has been seen before, reuse its number. If not, give it the next free number and put it on the worklist.
5. Record `δ(Dᵢ, a) = D_j` where `j` is `U`'s number.
6. Repeat from 2 until the worklist is empty.
7. `D_j` is accepting exactly when its set shares at least one state with `F`.

This is the method from Topic 3 — start from the row `{q0}`, fill each cell by taking the union of what the members do, and any new set appearing in a cell becomes a new row — with two additions the DNA machine forces on us. Every set has to be closed under ε before it becomes a row, and the empty set is a legal row rather than a blank cell.

Three points worth being able to defend out loud:

**It terminates.** `N` has 19 states, so there are at most 2¹⁹ subsets. Each subset is numbered at most once and goes on the worklist at most once, so the loop runs a finite number of times. The theoretical worst case is exponential; here we reach 13, because the ε-NFA's branches are disjoint and most subsets are never reachable from the start.

**The empty set earns a state.** Reading `C` in state `D0` gives `move = {}`, and the ε-closure of `{}` is `{}`. The construction treats that like any other new set and numbers it. It becomes D2, printed as `X` in the table, non-accepting, with all four symbols looping back to itself — the dead state (trap, absorbing state). It cannot be left out: δ must be total, so the cells have to lead somewhere, and once the automaton is there, no further input can rescue it. A DFA with a missing cell is not a DFA.

**Why acceptance is a set intersection.** `Dᵢ` is the set of states `N` could be in after reading the input. `N` accepts if *at least one* of those is accepting, so `Dᵢ` accepts exactly when `Dᵢ ∩ F ≠ ∅`. In the code that is one `&` on two Python sets.

### Pseudocode as implemented

```
D0 ← eclose({q0});  number(D0) ← 0;  worklist ← [D0]
while worklist not empty:
    T ← pop(worklist)
    for a in A, C, G, T:
        U ← eclose(move(T, a))
        if U not numbered: number(U) ← next++;  push(worklist, U)
        δ[number(T), a] ← number(U)
        if U ∩ F ≠ ∅: mark number(U) accepting
```

---

## 4. Diagrams

### 4.1 Input — the combined ε-NFA

This is the machine in `diagrams/06-Combined-NFA.jff`, redrawn. The dashed arrows are the ε-moves, and the five numbered blocks are the component DFAs of `diagrams/01-Start-ATG.jff` through `diagrams/05-Stop-TGA.jff`.

```mermaid
stateDiagram-v2
    direction LR
    [*] --> q0
    q0 --> q1 : A
    q1 --> q2 : T
    q2 --> q3 : G
    q3 --> q4 : ε
    q4 --> q5 : A
    q5 --> q6 : T
    q6 --> q5 : A
    q6 --> q7 : ε
    q6 --> q11 : ε
    q6 --> q15 : ε
    q7 --> q8 : T
    q8 --> q9 : A
    q9 --> q10 : A
    q11 --> q12 : T
    q12 --> q13 : A
    q13 --> q14 : G
    q15 --> q16 : T
    q16 --> q17 : G
    q17 --> q18 : A
    q10 --> [*]
    q14 --> [*]
    q18 --> [*]
```

Read the shape, not just the arrows. q3 to q4 is where the start codon hands over to the motif, and because that arrow is ε, no nucleotide may sit between `ATG` and the first `AT`. The three ε-arrows out of q6 are the nondeterminism: after a completed pair the machine guesses which stop codon is coming, and it guesses all three at once. The accepting states have no outgoing arrows at all, which is why a trailing symbol (`ATGATTAAA`) kills the run.

### 4.2 Output — the DFA from the subset construction

Same language, no guessing. The trap D2 (`X`) is left out of the drawing, along with the thirty-six arrows that run into it, so the spine stays readable; every symbol not drawn on a state goes to D2, and D2 stays in D2 forever.

```mermaid
stateDiagram-v2
    direction LR
    [*] --> D0
    D0 --> D1 : A
    D1 --> D3 : T
    D3 --> D4 : G
    D4 --> D5 : A
    D5 --> D6 : T
    D6 --> D5 : A
    D6 --> D7 : T
    D7 --> D8 : A
    D7 --> D9 : G
    D8 --> D10 : A
    D8 --> D11 : G
    D9 --> D12 : A
    D10 --> [*]
    D11 --> [*]
    D12 --> [*]
```

D6 carries `{q6, q7, q11, q15}`, where all three stop branches are live at once, and D7 carries `{q8, q12, q16}`, the first `T` of whichever stop codon is coming.

The D5 ⇄ D6 cycle is the `(AT)⁺` loop, and it is the only cycle outside the trap, so it is the only place where the DFA can read an unbounded amount of input. That matches `n ≥ 1` in the language definition.

Notice what the construction did with B's nondeterminism. In the NFA, reading `T` from q6 leaves three live branches; in the DFA that collapses into the single state D7 = {q8, q12, q16}. The branches do not disappear, they get bundled into one state's label. The `A` from D7 keeps the `TAA` and `TAG` branches and drops `TGA` (D8 = {q9, q13}), and the `G` keeps only `TGA` (D9 = {q17}). The subsets *are* the bookkeeping the NFA was doing at run time, done once at construction time instead.

### 4.3 Member D's minimisation, for comparison

D10, D11 and D12 are all accepting, and all four of their symbols lead to the trap, so no string can ever tell them apart. They are equivalent states, and table filling merges them into one. D's output has 11 states: the start, the trap, the eight states on the spine, and a single accepting state.

```mermaid
stateDiagram-v2
    direction LR
    [*] --> M0
    M0 --> M1 : A
    M1 --> M3 : T
    M3 --> M4 : G
    M4 --> M5 : A
    M5 --> M6 : T
    M6 --> M5 : A
    M6 --> M7 : T
    M7 --> M8 : A
    M7 --> M9 : G
    M8 --> M10 : A, G
    M9 --> M10 : A
    M10 --> [*]
```

My `README-part-c.md` predicted this merge before D's code existed, which is a small sanity check that the two parts agree about the automaton they are passing between them.

---

## 5. The construction, step by step

This is the trace `python3 part_c.py` prints, with the reasoning filled in. Each step is one row of the DFA table being discovered.

| Step | Expand | Set | New states found |
|---|---|---|---|
| 1 | D0 | {q0} | A → {q1} = **D1**; C, G, T → {} = **D2 (X)** |
| 2 | D1 | {q1} | T → {q2} = **D3** |
| 3 | X | {} | nothing; every symbol loops back to X |
| 4 | D3 | {q2} | G → closure{q3} = {q3,q4} = **D4** |
| 5 | D4 | {q3,q4} | A → {q5} = **D5** |
| 6 | D5 | {q5} | T → closure{q6} = {q6,q7,q11,q15} = **D6** |
| 7 | D6 | {q6,q7,q11,q15} | A → {q5} = D5 (back round the motif loop); T → {q8,q12,q16} = **D7** |
| 8 | D7 | {q8,q12,q16} | A → {q9,q13} = **D8**; G → {q17} = **D9** |
| 9 | D8 | {q9,q13} | A → {q10} = **D10** ✓; G → {q14} = **D11** ✓ |
| 10 | D9 | {q17} | A → {q18} = **D12** ✓ |
| 11–13 | D10, D11, D12 | {q10}, {q14}, {q18} | nothing; all four symbols go to X |

Step 4 is the one to point at in a demonstration. `move({q2}, G)` is `{q3}`, but q3 has an ε-arrow to q4, so the row that gets created is `{q3, q4}`. Skip the closure and the machine stalls at q3 with nothing to read next, and `ATGATTAA` is wrongly rejected. Step 6 is the same move at larger scale: `move({q5}, T) = {q6}`, and the closure pulls in q7, q11 and q15, which is how all three stop branches become live inside one DFA state.

Step 3 looks like a wasted line and is not. X is a real row, and filling it is what keeps δ total.

---

## 6. The transition table

The full `δ`, exactly as `part_c.py` prints it. `->` marks the start state, `*` marks accepting states, `X` is the dead state D2.

```
State  NFA states                 A     C     G     T
->D0   {q0}                       D1    X     X     X
D1     {q1}                       X     X     X     D3
X      {}                         X     X     X     X
D3     {q2}                       X     X     D4    X
D4     {q3,q4}                    D5    X     X     X
D5     {q5}                       X     X     X     D6
D6     {q6,q7,q11,q15}            D5    X     X     D7
D7     {q8,q12,q16}               D8    X     D9    X
D8     {q9,q13}                   D10   X     D11   X
D9     {q17}                      D12   X     X     X
*D10   {q10}                      X     X     X     X
*D11   {q14}                      X     X     X     X
*D12   {q18}                      X     X     X     X
```

Thirteen rows, four columns, no empty cells, one state per cell. That is the definition of a DFA satisfied line by line, and it is the artefact Part D consumes.

Worked run of `ATGATATTAG`, the same string B traces in its README:

```
D0 --A--> D1 --T--> D3 --G--> D4 --A--> D5 --T--> D6
   --A--> D5 --T--> D6 --T--> D7 --A--> D8 --G--> D11    accept (D11 ∈ F′)
```

Ten symbols, ten lookups, one state in hand at every point. Compare B's trace of the same string, which carries `{q6, q7, q11, q15}` through the middle of the run. Same answer, different amount of work, and that difference is the reason this part exists.

And a rejection, `ATGTAA`, where `n = 0`:

```
D0 --A--> D1 --T--> D3 --G--> D4 --T--> X ... X      reject
```

D4 has no `T` arrow other than the one into the trap, because the language insists on at least one `AT` pair before any stop codon. The run dies at the fourth symbol and the remaining symbols cannot bring it back.

---

## 7. Why the construction is correct

The argument is an invariant on the subsets. Let `δ̂` be the extended transition function from Topic 1, extended to sets in the obvious way.

**Claim.** For every input string `w`, `δ̂(D₀, w)` is numbered by exactly the set of `N`-states reachable from `q₀` on `w`, including ε-moves.

*Base case.* For `w = ε`, the DFA sits in `D₀`, and `D₀` was defined as `ε-closure({q₀})`, which is precisely the set of states `N` can be in before reading anything.

*Inductive step.* Suppose it holds for `w`, so the DFA is in the state numbering `T`, the reachable set. Reading one more symbol `a`, the states `N` can reach are `ε-closure(move(T, a))`. Step 3 of the algorithm computes exactly that set and step 5 points `δ` at its number. So it holds for `wa`.

By induction it holds for every string. Then `M` accepts `w` iff `δ̂(D₀, w) ∩ F ≠ ∅` iff `N` accepts `w`, which is the acceptance rule from step 7. Hence `L(M) = L(N)`, and since `L(N) = L` by B's construction, `L(M) = L`. ∎

Two side observations fall out of the same argument. The DFA needs no ε-column, because the closure has already been applied to every set before it became a state, so the ε-moves are compiled into the state labels. And `L` is regular, since a DFA accepts it — which is the standard way the equivalence of DFAs, NFAs and ε-NFAs gets used in practice.

---

## 8. Testing and evidence

A proof is one thing and a working program is another, so `part_c.py` ends with its own checks and the repository has a cross-part suite on top.

Twelve hand-picked cases, each chosen to hit a specific clause of the definition:

| Input | Expected | What it tests |
|---|---|---|
| `ATGATTAA` | accept | `n = 1`, stop `TAA` |
| `ATGATATTAG` | accept | `n = 2`, stop `TAG` |
| `ATGATATATTGA` | accept | `n = 3`, stop `TGA` |
| `ATG(AT)⁷TAA`, `ATG(AT)⁷TGA` | accept | the motif loop past what the sweep reaches |
| `ATGTAA` | reject | `n = 0`, motif missing |
| `ATGATTA` | reject | stop codon cut short |
| `ATGATTAAA` | reject | trailing symbol, accepting states are sinks |
| `CATGATTAA` | reject | leading symbol, full match only |
| `ATGCGATACGTTAGCTAATGCC` | reject | the example from the brief, a substring match that is not a full match |
| `ATG(AT)⁷TA` | reject | truncated stop after a long motif |
| empty string | reject | `ε ∉ L` |

Then the exhaustive part. `part_c.py` enumerates every string over {A, C, G, T} up to length 10 — 1,398,101 of them — and compares three independent implementations on each one: the DFA, a direct simulation of the ε-NFA, and Python's `re` against `ATG(AT)+(TAA|TAG|TGA)`. Six strings are accepted (`ATGATTAA`, `ATGATTAG`, `ATGATTGA` and the three length-10 words with `n = 2`), and there are no disagreements. `test_analyzer.py` runs the same sweep across the whole group's code, so Part B's NFA, my DFA built from B's NFA, my DFA built from my own stand-in NFA, and Part D's minimised DFA all have to agree with the regex on all 1,398,101 strings.

Current result: 10 tests, OK, about 35 seconds.

This is a sanity check, not a proof. A bug that only shows up at length 11 or beyond would slip through, and the length-10 bound is why the twelve cases include the longer motif strings. The proof is §7; the sweep is there to catch the gap between the proof and the typing.

---

## 9. Code map

`part_c.py`, Python 3, standard library only. Translated from the original Java version (`Nfa.java`, `CombinedNfa.java`, `Dfa.java`, `SubsetConstruction.java`, `Main.java`) so the group's four parts run as one program.

| Name | Role |
|---|---|
| `class Nfa` | the ε-NFA: `moves`, `epsilon`, `accept_states`, plus `epsilon_closure`, `move`, `accepts` |
| `class Dfa` | the result: `table`, `label` (D-number → set of q's), `accept_states`, plus `accepts`, `print_table` |
| `build_combined_nfa()` | Part C's own copy of the combined NFA, same q-numbering as B's, so this part runs standalone |
| `subset_construction(nfa)` | the algorithm of §3; prints the §5 trace unless `verbose=False` |
| `sweep()`, `test()`, `check()` | the evidence of §8 |

`Dfa.label` is the part that makes the output explainable rather than just correct: every DFA state keeps the set of NFA states it came from, which is what fills the second column of the table in §6 and lets a reader follow the construction backwards.

```text
python3 part_c.py                       # trace, table, 12 tests, exhaustive sweep
python3 part_c.py ATGATTAA ATGTAA       # classify your own sequences
python3 analyzer.py ATGATATTAG          # A → B → C → D on one sequence
python3 -m unittest test_analyzer       # the cross-part suite
```

---

## 10. Interfaces with the other members

Part B's `build_nfa()` returns an `NFA` whose transitions are keyed `(state, base) → set`; mine expects `state → symbol → set`. `analyzer.py` converts between the two in about ten lines and feeds the real NFA through `subset_construction()`. No one's code was modified to make the join work, which was possible only because B numbered the states q0–q18 exactly as Part C's stand-in did.

Going the other way, Part D's `DFA` constructor wants `(states, alphabet, transitions, start_state, accept_states)` with transitions keyed `(state, symbol)`. `analyzer.py` flattens my nested table into that shape and calls `.minimize()`. The trap state matters here: D's table-filling needs a total transition function to compare states symbol by symbol, so the dead state that §3 insisted on is also what keeps D's algorithm well defined.

Part A sits upstream and is independent. Its validation DFA rejects anything outside Σ before my DFA ever sees the string, which is why `part_c.py` only carries a light `[ACGT]*` guard of its own rather than duplicating A's machine.

---

## 11. Limits and honest caveats

The DFA recognises `L` and nothing else, so it answers one question: is this entire string a word of `L`? It does not find genes inside a longer sequence. A substring search would need `Σ*` loops bracketing the pattern, which is a different automaton and a different language, `Σ* L Σ*`.

Thirteen states is small because B's branches barely overlap. Subset construction is exponential in the worst case, and if a future version of the pattern allowed overlapping motifs or optional spacers, the state count would climb quickly. The code does not guard against that; it would simply build a bigger table.

The construction keeps unreachable subsets out by only expanding what the worklist reaches, but it does not minimise. D10, D11 and D12 survive as separate states in my output even though no string distinguishes them. Removing them is Part D's job, and leaving that visible is deliberate: it shows the raw subset construction result before minimisation, which is what the method actually produces.

---

## 12. Talking points for the oral demonstration

Run `python3 part_c.py` and stay on the trace for the first minute. Point at step 4 and say why the row is `{q3, q4}` rather than `{q3}` — that single ε-closure is the heart of the whole part. Then step 7, where one `T` takes `{q6, q7, q11, q15}` to `{q8, q12, q16}` and three NFA branches become one DFA state.

Move to the table and make the DFA claim concretely: thirteen rows, no empty cells, one state per cell, and the row `X` is why. Then run `python3 analyzer.py ATGATATTAG` and show the same string traced by B's NFA as sets and by my DFA as single states, side by side.

If you get asked why the conversion is allowed at all, the answer is Rabin–Scott: every NFA has an equivalent DFA, and §7 is the construction that proves it for this machine. If you get asked what it costs, the answer is up to 2¹⁹ subsets in theory and 13 in practice, and the reason for the gap is that the worklist only ever expands sets that are actually reachable from the start state.
