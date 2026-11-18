
# CIT3006 DNA Sequence Pattern Analyzer
# PART 1: Start-Codon and Validation Module

DNA_BASES = {"A", "C", "G", "T"}

# ------------------------------------------
# 1. VALIDATION DFA
# ------------------------------------------

validation_transitions = {
    "v0": {
        "A": "vok",
        "C": "vok",
        "G": "vok",
        "T": "vok",
        "OTHER": "vtrap"
    },
    "vok": {
        "A": "vok",
        "C": "vok",
        "G": "vok",
        "T": "vok",
        "OTHER": "vtrap"
    },
    "vtrap": {
        "A": "vtrap",
        "C": "vtrap",
        "G": "vtrap",
        "T": "vtrap",
        "OTHER": "vtrap"
    }
}


def validate_dna(sequence):
    state = "v0"
    invalid_positions = []

    print("\nVALIDATION DFA TRACE")
    print("Initial state:", state)

    for position, base in enumerate(sequence, start=1):
        symbol = base if base in DNA_BASES else "OTHER"
        next_state = validation_transitions[state][symbol]

        print(
            f"Position {position}: {base} | "
            f"{state} -> {next_state}"
        )

        if symbol == "OTHER":
            invalid_positions.append(position)

        state = next_state

    accepted = state == "vok"

    print("Final validation state:", state)
    print("Validation result:", "ACCEPTED" if accepted else "REJECTED")

    if invalid_positions:
        print("Invalid character position(s):", invalid_positions)

    return accepted


# ------------------------------------------
# 2. START-CODON DFA
# Checks whether the sequence BEGINS with ATG
# ------------------------------------------

start_transitions = {
    "q0": {"A": "q1", "C": "qd", "G": "qd", "T": "qd"},
    "q1": {"A": "qd", "C": "qd", "G": "qd", "T": "q2"},
    "q2": {"A": "qd", "C": "qd", "G": "q3", "T": "qd"},
    "q3": {"A": "q3", "C": "q3", "G": "q3", "T": "q3"},
    "qd": {"A": "qd", "C": "qd", "G": "qd", "T": "qd"}
}


def check_start_codon(sequence):
    state = "q0"
    accepting_position = None

    print("\nSTART-CODON DFA TRACE")
    print("Required start codon: ATG")
    print("Initial state:", state)

    for position, base in enumerate(sequence, start=1):
        # Invalid symbols are handled by the validation DFA.
        if base not in DNA_BASES:
            print(
                f"Position {position}: {base} | "
                "Invalid DNA character; start-codon check stops."
            )
            break

        previous_state = state
        state = start_transitions[state][base]

        print(
            f"Position {position}: {base} | "
            f"{previous_state} -> {state}"
        )

        if state == "q3" and accepting_position is None:
            accepting_position = position
            print(
                f"ACCEPTING STATE REACHED at position "
                f"{position}: the prefix is ATG."
            )

        if state == "qd":
            print(
                f"TRAP STATE REACHED at position {position}."
            )
            break

    accepted = state == "q3"

    print("Final start-codon state:", state)
    print("Start-codon result:", "ACCEPTED" if accepted else "REJECTED")

    if accepted:
        print("Accepted start codon: ATG")
        print("Start-codon positions: 1-3")
    else:
        print("The sequence does not begin with ATG.")

    return accepted


# ------------------------------------------
# 3. MAIN PROGRAM
# ------------------------------------------

def main():
    sequence = input("Enter a DNA sequence: ").strip().upper()

    if not sequence:
        print("No DNA sequence was entered.")
        return

    print("\n===================================")
    print("DNA SEQUENCE PATTERN ANALYZER")
    print("PART 1: START-CODON AND VALIDATION")
    print("===================================")
    print("Input sequence:", sequence)
    print("Sequence length:", len(sequence))

    valid = validate_dna(sequence)

    if valid:
        start_found = check_start_codon(sequence)

        print("\n========== FINAL SUMMARY ==========")
        print("DNA validation: ACCEPTED")
        print(
            "Start-codon DFA:",
            "ACCEPTED" if start_found else "REJECTED"
        )
    else:
        print("\n========== FINAL SUMMARY ==========")
        print("DNA validation: REJECTED")
        print("Start-codon result: Not evaluated.")
        print("Correct the invalid DNA character(s) and try again.")

    print("===================================")


if __name__ == "__main__":
    main()
