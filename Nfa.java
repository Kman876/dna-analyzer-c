import java.util.*;

// Simple epsilon-NFA. States are just ints (q0, q1, ...).
public class Nfa {
    int start;
    Set<Integer> acceptStates = new TreeSet<>();
    Set<Integer> allStates = new TreeSet<>();

    // state -> symbol -> set of next states
    Map<Integer, Map<Character, Set<Integer>>> moves = new HashMap<>();
    // state -> states reachable with one epsilon step
    Map<Integer, Set<Integer>> epsilon = new HashMap<>();

    void addMove(int from, char symbol, int to) {
        // the subset construction only follows A, C, G, T, so anything else would be silently lost
        if (new String(Dfa.ALPHABET).indexOf(symbol) < 0) {
            throw new IllegalArgumentException("symbol not in the alphabet: " + symbol);
        }
        allStates.add(from);
        allStates.add(to);
        moves.computeIfAbsent(from, k -> new HashMap<>())
             .computeIfAbsent(symbol, k -> new TreeSet<>())
             .add(to);
    }

    void addEpsilon(int from, int to) {
        allStates.add(from);
        allStates.add(to);
        epsilon.computeIfAbsent(from, k -> new TreeSet<>()).add(to);
    }

    // everything we can reach from the given states using only epsilon moves
    // (includes the states themselves)
    Set<Integer> epsilonClosure(Set<Integer> states) {
        Set<Integer> closure = new TreeSet<>(states);
        Deque<Integer> stack = new ArrayDeque<>(states);

        while (!stack.isEmpty()) {
            int current = stack.pop();
            for (int s : epsilon.getOrDefault(current, Set.of())) {
                if (closure.add(s)) {   // add() returns false if we already had it
                    stack.push(s);
                }
            }
        }
        return closure;
    }

    // run the NFA directly, keeping track of every state we could be in
    boolean accepts(String input) {
        Set<Integer> current = epsilonClosure(Set.of(start));
        for (char c : input.toCharArray()) {
            current = epsilonClosure(move(current, c));
        }
        return !Collections.disjoint(current, acceptStates);
    }

    // states reachable from the set on one symbol (no epsilon here)
    Set<Integer> move(Set<Integer> states, char symbol) {
        Set<Integer> result = new TreeSet<>();
        for (int s : states) {
            result.addAll(moves.getOrDefault(s, Map.of()).getOrDefault(symbol, Set.of()));
        }
        return result;
    }
}
