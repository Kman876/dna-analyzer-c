// Stand-in for Member B's combined NFA so this part can be tested on its own.
// TODO: replace with B's NFA when ready (same state numbering would be nice).
//
//   Start codon ATG : q0 -A-> q1 -T-> q2 -G-> q3
//   Motif (AT)+     : q4 -A-> q5 -T-> q6,  q6 -A-> q5
//   Stop TAA        : q7  -T-> q8  -A-> q9  -A-> q10
//   Stop TAG        : q11 -T-> q12 -A-> q13 -G-> q14
//   Stop TGA        : q15 -T-> q16 -G-> q17 -A-> q18
//
//   epsilon: q3 -> q4,  q6 -> q7, q6 -> q11, q6 -> q15
//   accepting: q10, q14, q18
public class CombinedNfa {

    static Nfa build() {
        Nfa nfa = new Nfa();
        nfa.start = 0;

        // start codon
        nfa.addMove(0, 'A', 1);
        nfa.addMove(1, 'T', 2);
        nfa.addMove(2, 'G', 3);

        // middle motif, one or more "AT"
        nfa.addMove(4, 'A', 5);
        nfa.addMove(5, 'T', 6);
        nfa.addMove(6, 'A', 5);

        // stop codons
        nfa.addMove(7, 'T', 8);
        nfa.addMove(8, 'A', 9);
        nfa.addMove(9, 'A', 10);

        nfa.addMove(11, 'T', 12);
        nfa.addMove(12, 'A', 13);
        nfa.addMove(13, 'G', 14);

        nfa.addMove(15, 'T', 16);
        nfa.addMove(16, 'G', 17);
        nfa.addMove(17, 'A', 18);

        // glue the pieces together
        nfa.addEpsilon(3, 4);
        nfa.addEpsilon(6, 7);
        nfa.addEpsilon(6, 11);
        nfa.addEpsilon(6, 15);

        nfa.acceptStates.add(10);
        nfa.acceptStates.add(14);
        nfa.acceptStates.add(18);
        return nfa;
    }
}
