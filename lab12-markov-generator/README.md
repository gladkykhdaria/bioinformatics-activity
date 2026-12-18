# Lab 12 - Markov Chain Generator and Values to States

## Task

1. From the sequence S = ABBDCADBCA, build the transition matrix (counts N, probabilities P).
2. Turn the matrix into something that can produce data: a Markov generator.
3. Start in a state, use one random number from 1 to 10 per step, and write the new sequence OUT.
4. Compare the share of each state in INPUT and OUT.
5. Work with measured values instead of letters: turn the numbers 23, 45, 61, 72, 54, 68, 79, 29, 36, 31 into 4 states.
6. Find a direct formula that gives the state of each value, and a rounding rule that gives exactly 4 states.

## Files

| File | What it does |
|---|---|
| `markov_generator.py` | Counts N and P, prints the 1-10 regions, runs the generator, compares INPUT and OUT, converts values to states with f(n) and D(i), saves two charts |
| `markov-generator-lab.html` | The same in the browser, step by step, with every value editable |
| `input_vs_out.png` | % of each state in INPUT and OUT |
| `values_to_states.png` | The values with the 4 bands of height f(4) |

## How to run

```
python markov_generator.py
python markov_generator.py --start C --numbers 7 2 5 4
python markov_generator.py --random 30
python markov_generator.py --values 12 40 33 8 27 --states 3
```

For the web version, open `markov-generator-lab.html` in a browser.

## 1. The transition matrix

S = ABBDCADBCA has 10 letters, so 9 pairs: AB BB BD DC CA AD DB BC CA.

$$
p_{i,j} = \frac{N_{i,j}}{\sum_k N_{i,k}}
$$

| P | A | B | C | D |
|---|---|---|---|---|
| **A** | 0 | 0.5 | 0 | 0.5 |
| **B** | 0 | 0.33 | 0.33 | 0.33 |
| **C** | 1 | 0 | 0 | 0 |
| **D** | 0 | 0.5 | 0.5 | 0 |

## 2. From the matrix to a generator

The matrix is the memory of what the measured sequence did. To make it produce something, every row becomes a line from 1 to 10, cut into regions as wide as the probabilities. A number $x$ stands for $x/10$ of the line, and the next state is the first one whose cumulative probability reaches $x/10$:

| line of | regions |
|---|---|
| A | B = 1-5, D = 6-10 |
| B | B = 1-3, C = 4-6, D = 7-10 |
| C | A = 1-10 |
| D | B = 1-5, C = 6-10 |

The regions are fixed (the memory) and the random number is the chance. Together they make the generator stochastic: one step can't be predicted, but over many steps every region is hit as often as its probability.

## 3. The run

Start in A, numbers 7 6 5 2 1 3 5 4 6 4 9 2 1 4 5:

```
A -7-> D -6-> C -5-> A -2-> B -1-> B -3-> B -5-> C -4-> A
  -6-> D -4-> B -9-> D -2-> B -1-> B -4-> C -5-> A
```

**OUT = ADCABBBCADBDBBCA** (16 letters)

## 4. INPUT vs OUT

| State | INPUT | OUT |
|---|---|---|
| A | 3 : 10 = 30% | 4 : 16 = 25% |
| B | 3 : 10 = 30% | 6 : 16 = 37.5% |
| C | 2 : 10 = 20% | 3 : 16 = 18.75% |
| D | 2 : 10 = 20% | 3 : 16 = 18.75% |

OUT is not a copy of S. It follows the transition probabilities, so with many more numbers its shares move towards the long-run values of P.

## 5. From values to states

$$
f(n) = \frac{\max(S) - \min(S)}{n} = \frac{79 - 23}{4} = 14
$$

The range is cut into 4 bands of height 14: A = 23 to 37, B = 37 to 51, C = 51 to 65, D = 65 to 79. Each value gets the state of its band:

S = 23, 45, 61, 72, 54, 68, 79, 29, 36, 31 → **S′ = ABCDCDDAAA**

More states means finer resolution, but P has $n \times n$ cells and 10 values give only 9 transitions, so too many states leave most of P empty.

## 6. Direct formula and rounding

$$
D(i) = \frac{s(i) - \max(S')}{f(n)}
$$

$\max(S') = D$, the highest state, whose top border is $\min(S) + 4 \cdot f(4) = 79$. So $D(i)$ goes from $-4$ (for 23) to $0$ (for 79).

Rounding up or down alone gives 5 different results, because both ends are whole numbers. So I round down and shift:

$$
\text{digit} = \lfloor D(i) \rfloor + 5, \qquad \text{and the maximum itself stays in the top state, } 4
$$

| s(i) | 23 | 45 | 61 | 72 | 54 | 68 | 79 | 29 | 36 | 31 |
|---|---|---|---|---|---|---|---|---|---|---|
| D(i) | -4.00 | -2.43 | -1.29 | -0.50 | -1.79 | -0.79 | 0.00 | -3.57 | -3.07 | -3.43 |
| digit | 1 | 2 | 3 | 4 | 3 | 4 | 4 | 1 | 1 | 1 |

**S′ = 1234344111**, the same as ABCDCDDAAA with 1 = A, 2 = B, 3 = C, 4 = D. After rounding, the digits themselves are the states.

| Function | What it does |
|---|---|
| `count_matrix` | counts every pair of neighbours |
| `probability_matrix` | $N_{i,j} / \sum_k N_{i,k}$ as exact fractions |
| `next_state` | next state for a number $x$ from 1 to 10 |
| `regions` | which numbers lead to which state on each line |
| `generate` | the whole run from a start state and a list of numbers |
| `to_states` | f(n), D(i), rounding and the digit / letter of every value |

## Things I noticed

- The same matrix gives a different OUT for different random numbers, but the statistics stay the same.
- C always goes to A (its whole line is A), so after C there is no randomness at all.
- With only whole numbers 1 to 10, a probability like 1/3 becomes 3 or 4 numbers out of 10, so the regions are slightly rounded.

## Questions I had for the professor

1. Is it better to use more numbers on the line (1 to 100) so the regions match the probabilities exactly?
2. For measured values, how do we choose n: is there a rule based on how many values we have?
3. Would bands of equal size (f(n)) or bands with the same number of values in each be better for real measurements?
