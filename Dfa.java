import java.util.*;

// DFA produced by the subset construction.
// Each DFA state is numbered D0, D1, ... and remembers which NFA states it stands for.
public class Dfa {
    static final char[] ALPHABET = {'A', 'C', 'G', 'T'};

    int start;
    Set<Integer> acceptStates = new TreeSet<>();
    Map<Integer, Map<Character, Integer>> table = new TreeMap<>();
    Map<Integer, Set<Integer>> label = new TreeMap<>();   // D-number -> set of q's

    void addTransition(int from, char symbol, int to) {
        table.computeIfAbsent(from, k -> new TreeMap<>()).put(symbol, to);
    }

    boolean accepts(String input) {
        int current = start;
        for (char c : input.toCharArray()) {
            Integer next = table.get(current).get(c);
            if (next == null) return false;   // symbol not in the alphabet
            current = next;
        }
        return acceptStates.contains(current);
    }

    int size() {
        return table.size();
    }

    void printTable() {
        System.out.printf("%-6s %-26s", "State", "NFA states");
        for (char c : ALPHABET) System.out.printf(" %-5s", c);
        System.out.println();

        for (int d : table.keySet()) {
            String marker = "";
            if (d == start) marker += "->";
            if (acceptStates.contains(d)) marker += "*";

            System.out.printf("%-6s %-26s", marker + name(d), setToString(label.get(d)));
            for (char c : ALPHABET) {
                System.out.printf(" %-5s", name(table.get(d).get(c)));
            }
            System.out.println();
        }
        System.out.println("(-> start, * accepting, X = dead/trap state if there is one, its NFA set is {})");
    }

    String name(int d) {
        return label.get(d).isEmpty() ? "X" : "D" + d;
    }

    static String setToString(Set<Integer> set) {
        if (set.isEmpty()) return "{}";
        StringBuilder sb = new StringBuilder("{");
        for (int q : set) {
            if (sb.length() > 1) sb.append(",");
            sb.append("q").append(q);
        }
        return sb.append("}").toString();
    }
}
