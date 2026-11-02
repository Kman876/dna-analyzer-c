// Member C - NFA to DFA conversion module
// Target language: L = ATG (AT)^n {TAA | TAG | TGA}, n >= 1
import java.util.regex.Pattern;

public class Main {

    public static void main(String[] args) {
        Nfa nfa = CombinedNfa.build();
        System.out.println("Combined NFA has " + nfa.allStates.size() + " states, accepting "
                + Dfa.setToString(nfa.acceptStates));
        System.out.println();

        System.out.println("Running subset construction...");
        Dfa dfa = SubsetConstruction.convert(nfa);
        System.out.println();
        System.out.println("DFA transition table (" + dfa.size() + " states):");
        dfa.printTable();
        System.out.println();

        // if strings were passed on the command line, just check those
        if (args.length > 0) {
            int invalid = 0;
            for (String s : args) invalid += check(dfa, s.trim());
            if (invalid > 0) System.exit(1);
            return;
        }

        System.out.println("Test cases:");
        int failed = 0;
        failed += test(dfa, "ATGATTAA", true);
        failed += test(dfa, "ATGATATTAG", true);
        failed += test(dfa, "ATGATATATTGA", true);
        failed += test(dfa, "ATGTAA", false);          // n = 0, motif missing
        failed += test(dfa, "ATGATTA", false);         // stop codon cut off
        failed += test(dfa, "ATGATTAAA", false);       // extra symbol at the end
        failed += test(dfa, "CATGATTAA", false);       // extra symbol at the front (full match only)
        failed += test(dfa, "ATGCGATACGTTAGCTAATGCC", false);   // example from the brief
        failed += test(dfa, "", false);
        // the sweep below only reaches n = 1 and n = 2, so try longer ones here
        String longer = "ATG" + "AT".repeat(7);
        failed += test(dfa, longer + "TAA", true);
        failed += test(dfa, longer + "TGA", true);
        failed += test(dfa, longer + "TA", false);
        System.out.println(failed == 0 ? "All test cases passed." : failed + " test case(s) FAILED.");
        System.out.println();

        // compare the DFA with the NFA and with Java's regex for every string up to
        // length 10. This is a sanity check on small inputs, not a proof - the
        // proof is the subset construction itself.
        int maxLen = 10;
        long[] counts = {0, 0, 0};   // checked, accepted, mismatches
        sweep(dfa, nfa, "", maxLen, counts);
        System.out.println("Checked " + counts[0] + " strings over {A,C,G,T} up to length " + maxLen
                + ": " + counts[1] + " accepted, " + counts[2] + " mismatches (DFA vs NFA vs regex).");

        if (failed > 0 || counts[2] > 0) System.exit(1);
    }

    static final Pattern PATTERN = Pattern.compile("ATG(AT)+(TAA|TAG|TGA)");

    static void sweep(Dfa dfa, Nfa nfa, String s, int maxLen, long[] counts) {
        boolean byDfa = dfa.accepts(s);
        boolean byNfa = nfa.accepts(s);
        boolean byRegex = PATTERN.matcher(s).matches();
        counts[0]++;
        if (byDfa) counts[1]++;
        if (byDfa != byNfa || byDfa != byRegex) {
            counts[2]++;
            System.out.println("  mismatch: " + s);
        }
        if (s.length() == maxLen) return;
        for (char c : Dfa.ALPHABET) sweep(dfa, nfa, s + c, maxLen, counts);
    }

    static String show(String input) {
        return input.isEmpty() ? "(empty)" : input;
    }

    static int test(Dfa dfa, String input, boolean expected) {
        boolean result = dfa.accepts(input);
        System.out.printf("  %-24s expected %-7s got %-7s %s%n", show(input),
                expected ? "ACCEPT" : "REJECT", result ? "ACCEPT" : "REJECT",
                result == expected ? "PASS" : "FAIL");
        return result == expected ? 0 : 1;
    }

    static int check(Dfa dfa, String input) {
        // quick symbol check here - the real validation DFA is Member A's part
        if (!input.matches("[ACGT]*")) {
            System.out.println(input + " -> INVALID (only A, C, G, T allowed)");
            return 1;
        }
        System.out.println(show(input) + " -> " + (dfa.accepts(input) ? "ACCEPTED" : "REJECTED"));
        return 0;
    }
}
