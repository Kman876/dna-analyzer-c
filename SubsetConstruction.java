import java.util.*;

// NFA -> DFA using the powerset (subset) construction.
//
// Every DFA state stands for a set of NFA states. We start from the closure of
// the NFA start state and keep a queue of sets we still have to expand. To expand
// a set we follow each letter (move), then add the epsilon closure of the result.
// A result we haven't seen yet gets the next D number and goes on the queue.
// A DFA state is accepting if its set holds at least one NFA accepting state.
public class SubsetConstruction {

    static Dfa convert(Nfa nfa) {
        Dfa dfa = new Dfa();

        Map<Set<Integer>, Integer> seen = new HashMap<>();   // set -> D number
        Queue<Set<Integer>> worklist = new ArrayDeque<>();
        int nextId = 0;

        Set<Integer> startSet = nfa.epsilonClosure(Set.of(nfa.start));
        seen.put(startSet, nextId);
        dfa.label.put(nextId, startSet);
        dfa.start = nextId++;
        worklist.add(startSet);
        if (!Collections.disjoint(startSet, nfa.acceptStates)) dfa.acceptStates.add(dfa.start);

        int step = 1;
        while (!worklist.isEmpty()) {
            Set<Integer> current = worklist.poll();
            int fromId = seen.get(current);
            System.out.printf("step %2d: expand %s = %s%n", step++, dfa.name(fromId), Dfa.setToString(current));

            for (char symbol : Dfa.ALPHABET) {
                Set<Integer> moved = nfa.move(current, symbol);
                Set<Integer> nextSet = nfa.epsilonClosure(moved);

                Integer toId = seen.get(nextSet);
                if (toId == null) {
                    toId = nextId++;
                    seen.put(nextSet, toId);
                    dfa.label.put(toId, nextSet);
                    worklist.add(nextSet);
                    if (!Collections.disjoint(nextSet, nfa.acceptStates)) dfa.acceptStates.add(toId);
                }
                dfa.addTransition(fromId, symbol, toId);

                // show the working, but skip the moves that fall into the trap state
                if (!nextSet.isEmpty()) {
                    System.out.printf("         on %c: move = %s, closure = %s -> %s%n", symbol,
                            Dfa.setToString(moved), Dfa.setToString(nextSet), dfa.name(toId));
                }
            }
        }

        return dfa;
    }
}
