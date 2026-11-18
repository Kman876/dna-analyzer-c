from collections import deque

class DFA:
    def __init__(self, states, alphabet, transitions, start_state, accept_states):
        """
        Initializes a Deterministic Finite Automaton (DFA).
        
        :param states: Set or iterable of state identifiers (e.g., strings or ints)
        :param alphabet: Set or iterable of input symbols (e.g., {'A', 'C', 'G', 'T'})
        :param transitions: Dict mapping (state, symbol) -> next_state
        :param start_state: The initial start state
        :param accept_states: Set or iterable of accepting/final states
        """
        self.states = set(states)
        self.alphabet = set(alphabet)
        self.transitions = dict(transitions)  # Format: {(state, symbol): next_state}
        self.start_state = start_state
        self.accept_states = set(accept_states)

    def remove_unreachable_states(self):
        """Removes states that cannot be reached from the start state using BFS."""
        visited = set()
        queue = deque([self.start_state])
        visited.add(self.start_state)

        while queue:
            curr = queue.popleft()
            for symbol in self.alphabet:
                nxt = self.transitions.get((curr, symbol))
                if nxt is not None and nxt not in visited:
                    visited.add(nxt)
                    queue.append(nxt)

        new_states = visited
        new_accept = self.accept_states.intersection(new_states)
        new_transitions = {
            (s, sym): tgt for (s, sym), tgt in self.transitions.items() 
            if s in new_states and tgt in new_states
        }
        
        return DFA(new_states, self.alphabet, new_transitions, self.start_state, new_accept)

    def minimize(self):
        """Minimizes the DFA using Hopcroft's Table-Filling Algorithm."""
        # Step 1: Strip unreachable states first
        dfa = self.remove_unreachable_states()
        states = list(dfa.states)
        n = len(states)
        
        # Initialize table for distinguishable pairs (n x n boolean matrix)
        distinguishable = [[False] * n for _ in range(n)]
        
        # Step 2: Base case - mark pairs where one is accepting and the other is not
        for i in range(n):
            for j in range(i + 1, n):
                s1, s2 = states[i], states[j]
                if (s1 in dfa.accept_states) != (s2 in dfa.accept_states):
                    distinguishable[i][j] = True

        # Step 3: Iteratively mark pairs as distinguishable
        changed = True
        while changed:
            changed = False
            for i in range(n):
                for j in range(i + 1, n):
                    if not distinguishable[i][j]:
                        s1, s2 = states[i], states[j]
                        for symbol in dfa.alphabet:
                            t1 = dfa.transitions.get((s1, symbol))
                            t2 = dfa.transitions.get((s2, symbol))
                            
                            if t1 is not None and t2 is not None:
                                idx1, idx2 = states.index(t1), states.index(t2)
                                if idx1 > idx2:
                                    idx1, idx2 = idx2, idx1
                                if distinguishable[idx1][idx2]:
                                    distinguishable[i][j] = True
                                    changed = True
                                    break

        # Step 4: Group equivalent states into equivalence classes
        equiv_classes = []
        visited_states = set()
        for i in range(n):
            s1 = states[i]
            if s1 in visited_states:
                continue
            group = {s1}
            for j in range(i + 1, n):
                s2 = states[j]
                if not distinguishable[i][j]:
                    group.add(s2)
                    visited_states.add(s2)
            equiv_classes.append(group)
            visited_states.add(s1)

        # Step 5: Construct the new minimized DFA from equivalence classes
        state_map = {}
        new_states = set()
        for group in equiv_classes:
            rep = min(group, key=str)  # Choose a consistent canonical representative
            for s in group:
                state_map[s] = rep
            new_states.add(rep)

        new_start = state_map[dfa.start_state]
        new_accept = {state_map[s] for s in dfa.accept_states}
        
        new_transitions = {}
        for (s, sym), tgt in dfa.transitions.items():
            mapped_s = state_map[s]
            mapped_tgt = state_map[tgt]
            new_transitions[(mapped_s, sym)] = mapped_tgt

        return DFA(new_states, dfa.alphabet, new_transitions, new_start, new_accept)


# Example test stub
if __name__ == "__main__":
    alphabet = {'A', 'C', 'G', 'T'}
    states = {'q0', 'q1', 'q2', 'q3'}
    transitions = {
        ('q0', 'A'): 'q1', ('q0', 'C'): 'q0', ('q0', 'G'): 'q0', ('q0', 'T'): 'q0',
        ('q1', 'A'): 'q1', ('q1', 'C'): 'q2', ('q1', 'G'): 'q0', ('q1', 'T'): 'q0',
        ('q2', 'A'): 'q1', ('q2', 'C'): 'q0', ('q2', 'G'): 'q3', ('q2', 'T'): 'q0',
        ('q3', 'A'): 'q3', ('q3', 'C'): 'q3', ('q3', 'G'): 'q3', ('q3', 'T'): 'q3',
    }
    start_state = 'q0'
    accept_states = {'q3'}

    dfa = DFA(states, alphabet, transitions, start_state, accept_states)
    min_dfa = dfa.minimize()
    print("Minimized States:", min_dfa.states)
    print("Minimized Start State:", min_dfa.start_state)
    print("Minimized Accept States:", min_dfa.accept_states)