# Lab 11 - Transition Probabilities, Stochastic Machines and Markov Chains

## Task

1. Take a short sequence (10 to 15 letters), count every transition in a 4 × 4 matrix (A, T, G, C × A, T, G, C) and turn the counts into transition probabilities.
2. Check which machines (state diagrams) are stochastic, starting with the 2-state examples from the board.
3. Build a stochastic machine with 3 states (A, B, C) and one with 4 states (A, B, C, D), where one state has 3 arrows going out. The matrix is given by hand or generated at random.
4. Start the machine from a state and calculate the probability of being in each state after $n$ steps (Markov chain). Plot every component on its own.
5. Repeat everything for a second sequence that contains a new symbol B, which turns out to be an absorbing state.

## Files

| File | What it does |
|---|---|
| `markov_states.py` | Counts, probability matrices (as fractions), stochastic check, absorbing states, Markov chain, charts |
| `transition-probability-lab.html` | The same in the browser: step-by-step counting, diagrams, editable 3- and 4-state machines, random machines, Markov chain with a chart for each state, the 5-state version with B |
| `markov_s1.png`, `markov_s2.png`, `markov_4states.png` | Charts made by the script (all states together, then one chart per state) |

## How to run

```
python markov_states.py
python markov_states.py --steps 20 --start T
python markov_states.py --seq ATGCTATGGABBBBB --steps 40
python markov_states.py --random4
```

For the web version, open `transition-probability-lab.html` in a browser.

## The idea

I look at a DNA sequence as a machine that jumps between states. After every letter it "chooses" the next one. If I count how often each letter is followed by each other letter and divide by the row total, I get the probability of every jump. Drawn with circles and arrows, this is a state diagram.

## 1. Counting and transition probabilities

S₁ from the board (in red):

```
S1 = ATTCGAATCCATTAG      15 letters -> 14 transitions
AT TT TC CG GA AA AT TC CC CA AT TT TA AG
```

On the board the states are renamed A, B, C, D = A, T, G, C.

| N | A | T | G | C | Σ |
|---|---|---|---|---|---|
| **A** | 1 | 3 | 1 | 0 | 5 |
| **T** | 1 | 2 | 0 | 2 | 5 |
| **G** | 1 | 0 | 0 | 0 | 1 |
| **C** | 1 | 0 | 1 | 1 | 3 |

$$
p_{i,j} = \frac{N_{i,j}}{\sum_{k=1}^{4} N_{i,k}}
$$

| P | A | T | G | C |
|---|---|---|---|---|
| **A** | 1/5 = 0.2 | 3/5 = 0.6 | 1/5 = 0.2 | 0 |
| **T** | 1/5 = 0.2 | 2/5 = 0.4 | 0 | 2/5 = 0.4 |
| **G** | 1 | 0 | 0 | 0 |
| **C** | 1/3 = 0.33 | 0 | 1/3 = 0.33 | 1/3 = 0.33 |

Every row adds up to 1, because after a letter some letter always comes next.

## 2. Is it a stochastic machine?

A machine is stochastic when from every state the next state is chosen by chance:

$$
0 \le p_{i,j} \le 1 \qquad \text{and} \qquad \sum_{j} p_{i,j} = 1 \ \text{for every row } i
$$

| Machine | Matrix | Result |
|---|---|---|
| 1 | A→B 1, B has no way out | not stochastic, row B adds up to 0 |
| 2 | A→B 1, B→A 1 | rows add up to 1, but every step is fixed, no randomness |
| 3 | A→B 1, B→A 0.5, B→B 0.5 | stochastic |
| 4 | all 0.5 | stochastic |

## 3. Machines with 3 and 4 states

3 states from the board: A → A, B, C with 1/3 each, B → C with 1, C → A, B with 0.5 each. On the board A's row is written as 0.33, 0.33, 0.33, which adds up to 0.99, so I use $\frac{1}{3}$ each.

4 states from the board, where A has 3 arrows going out:

| P | A | B | C | D |
|---|---|---|---|---|
| **A** | 0.6 | 0.2 | 0.2 | 0 |
| **B** | 0 | 0.2 | 0.8 | 0 |
| **C** | 0.5 | 0 | 0 | 0.5 |
| **D** | 0.5 | 0.5 | 0 | 0 |

The random generator always makes rows that add up to 1, and it always gives one state exactly 3 arrows out.

## 4. Markov chain: where is the machine after $n$ steps?

I can't know exactly where the machine will be, but I can calculate the probability of each state. I start from an initial vector with one component per state. Starting from A:

$$
\pi_0 = (1, 0, 0, 0)
$$

$$
\pi_{n+1} = \pi_n \cdot P \qquad \pi_{n+1}(j) = \sum_i \pi_n(i) \cdot p_{i,j}
$$

For the 4-state board machine:

| n | P(A) | P(B) | P(C) | P(D) |
|---|---|---|---|---|
| 0 | 1 | 0 | 0 | 0 |
| 1 | 0.6 | 0.2 | 0.2 | 0 |
| 2 | 0.46 | 0.16 | 0.28 | 0.10 |
| 3 | 0.466 | 0.174 | 0.22 | 0.14 |
| 10 | 0.4515 | 0.1882 | 0.2400 | 0.1203 |

It settles at about (0.451, 0.188, 0.241, 0.120). This matches the chart on the board, where A starts at 0.6 and goes down to about 0.45. For P from S₁ it settles at (1/3, 1/3, 2/15, 1/5).

## 5. Second sequence with B: an absorbing state

S₂ from the board (in black):

```
S2 = ATGCTATGGABBBBB      15 letters -> 14 transitions
AT TG GC CT TA AT TG GG GA AB BB BB BB BB
```

B is not DNA here, it's just a 5th symbol, so the matrices are 5 × 5.

| N | A | T | G | C | B | Σ |
|---|---|---|---|---|---|---|
| **A** | 0 | 2 | 0 | 0 | 1 | 3 |
| **T** | 1 | 0 | 2 | 0 | 0 | 3 |
| **G** | 1 | 0 | 1 | 1 | 0 | 3 |
| **C** | 0 | 1 | 0 | 0 | 0 | 1 |
| **B** | 0 | 0 | 0 | 0 | 4 | 4 |

| P | A | T | G | C | B |
|---|---|---|---|---|---|
| **A** | 0 | 2/3 | 0 | 0 | 1/3 |
| **T** | 1/3 | 0 | 2/3 | 0 | 0 |
| **G** | 1/3 | 0 | 1/3 | 1/3 | 0 |
| **C** | 0 | 1 | 0 | 0 | 0 |
| **B** | 0 | 0 | 0 | 0 | **1** |

$p_{B,B} = 1$, so B is an **absorbing state**: the machine can go in, but it never comes out.

Markov chain from A, $\pi_0 = (1, 0, 0, 0, 0)$:

| n | P(A) | P(T) | P(G) | P(C) | P(B) |
|---|---|---|---|---|---|
| 1 | 0 | 0.6667 | 0 | 0 | 0.3333 |
| 2 | 0.2222 | 0 | 0.4444 | 0 | 0.3333 |
| 3 | 0.1481 | 0.1481 | 0.1481 | 0.1481 | 0.4074 |
| 10 | 0.0778 | 0.1047 | 0.1145 | 0.0410 | 0.6620 |
| 30 | 0.0157 | 0.0203 | 0.0230 | 0.0083 | 0.9327 |

P(B) only goes up and tends to 1, so in the long run the vector is (0, 0, 0, 0, 1). On average it takes 10 steps to fall into B starting from A (13.5 from T, 13.75 from G, 14.5 from C).

| Function | What it does |
|---|---|
| `count_matrix` | counts every pair of neighbours |
| `probability_matrix` | $N_{i,j} / \sum_k N_{i,k}$ as exact fractions |
| `is_stochastic` | checks the row sums and whether there is any randomness |
| `absorbing_states` | finds states with $p_{i,i} = 1$ |
| `markov` | $\pi_{n+1} = \pi_n \cdot P$ for $n$ steps |
| `steps_to_absorb` | average number of steps until the machine reaches the absorbing state |
| `random_machine` | random stochastic 4-state machine with one state that has 3 arrows out |

## Things I noticed

- With a short sequence, a letter that only appears at the very end has an empty row, and then the matrix is not stochastic. In S₁ every letter is followed by something, so it works.
- Without an absorbing state, the vector settles at the same values whatever the start. With B, everything ends in B.
- Machine 2 passes the row-sum rule but has no randomness at all, so whether it counts as stochastic depends on the definition.

## Questions I had for the professor

1. Does machine 2 (A → B → A, always) count as stochastic, since its rows add up to 1 even though nothing is random?
2. In real DNA, what would an absorbing state mean? Something like the end of a gene or a poly-A tail?
3. How many steps does it take in general to reach the stationary vector, and does it depend on the second largest eigenvalue of P?
