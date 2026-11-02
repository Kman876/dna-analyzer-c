Member C - NFA to DFA (subset construction)

Compile:  javac *.java   (java is not on PATH here: use ~/jdk17/bin/javac and ~/jdk17/bin/java)
Run:      java Main                 (prints construction steps, table, tests, regex sweep)
          java Main ATGATTAA ...    (check your own sequences)

CombinedNfa.java is a placeholder for Member B's NFA. Swap it out when B is done.
The three accepting states that only lead to the dead state (D10, D11, D12 with the current
stand-in NFA) are equivalent, so Member D's minimization should merge them.

The regex sweep in Main compares the DFA, the NFA and Java's regex on every string up to length 10.
It is a sanity check on small inputs, not a proof.
Main exits with status 1 if any test case fails or the sweep finds a mismatch.
