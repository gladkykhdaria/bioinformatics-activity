# Lab 10 - Markov Chains and the Log-Likelihood Matrix

## Task

This is similar to Lab 09, but the matrix is built differently. Instead of looking at one letter at each position, I look at the transitions between neighbouring letters (A→C, C→G, ...). Two sequences train two models:

```
s0 = ACGTATCGATTCGATATCATACACGTAT        model +  (observed)  -> matrix p
s1 = ACGTAATCCTATCTTACTATTCTACTCAGTCCC   model -  (expected)  -> matrix b
```

From $p$ and $b$ I build the log-likelihood matrix and use it to scan a sequence with a sliding window.

## Files

| File | What it does |
|---|---|
| `markov_llm.py` | Counts the transitions, builds p, b and the LLM, scans a sequence or genome, prints the regions that look like model + and saves `scan.png` |
| `markov-chain-lab.html` | Same thing in the browser: counts, both matrices drawn as graphs, the LLM, a section about how to replace infinity, any window step by step, the scan chart |
| `scan.png` | Score line for s0 + s1 joined, made by the script |

## How to run

```
python markov_llm.py
python markov_llm.py --window 6
python markov_llm.py --inf floor --eps 0.000001
python markov_llm.py --mode pseudo
python markov_llm.py --neg -5 --pos 5 --zero 0
python markov_llm.py --genome ../genomes/NC_005816.fasta
```

By default the sequence I scan is s0 followed by s1, because then I know which part should look like which model.

For the web version, open `markov-chain-lab.html` in a browser.

## The idea

In some parts of DNA the order of the letters is not random. The best-known example is CpG islands: near the start of genes, a C followed by a G is much more common than in the rest of the genome. Counting single letters can't see this. A Markov chain looks at which letter comes next, so it notices that after C there is often a G.

## How it works

### 1. Counting transitions

I go through each training sequence and count every pair of neighbours. A sequence of $n$ letters has $n - 1$ pairs, so s0 gives 27 and s1 gives 32.

### 2. Transition matrices

$$
Tr^{+}_{f \to t} = \frac{\text{counts}(D^{+}_{ft})}{\text{counts}(N^{+}_{f})} \qquad
Tr^{-}_{f \to t} = \frac{\text{counts}(D^{-}_{ft})}{\text{counts}(N^{-}_{f})}
$$

$D_{ft}$ is how many times letter $f$ is followed by letter $t$, and $N_f$ is how many times $f$ is followed by anything. Each row adds up to 1. My matrices match the slide:

| p (from s0) | A | C | G | T | | b (from s1) | A | C | G | T |
|---|---|---|---|---|---|---|---|---|---|---|
| **A** | 0.00 | 0.33 | 0.00 | 0.67 | | **A** | 0.13 | 0.38 | 0.13 | 0.38 |
| **C** | 0.33 | 0.00 | 0.67 | 0.00 | | **C** | 0.10 | 0.30 | 0.10 | 0.50 |
| **G** | 0.50 | 0.00 | 0.00 | 0.50 | | **G** | 0.00 | 0.00 | 0.00 | 1.00 |
| **T** | 0.50 | 0.38 | 0.00 | 0.13 | | **T** | 0.42 | 0.42 | 0.00 | 0.17 |

### 3. Log-likelihood matrix

$$
\text{LLM}_{f,t} = \log_2\left(\frac{\text{observed}}{\text{expected}}\right) = \log_2\left(\frac{p_{f,t}}{b_{f,t}}\right)
$$

A positive value means the step is more typical for model +, and a negative value means it is more typical for model -. For example C→G is $\log_2(0.67 / 0.10) = 2.74$.

### 4. Infinity

When a probability is 0, the result is not a normal number:

$$
p = 0 \Rightarrow \log_2(0) = -\infty \qquad b = 0 \Rightarrow \log_2\left(\frac{p}{0}\right) = +\infty \qquad p = b = 0 \Rightarrow \frac{0}{0}
$$

I replace these with finite numbers. In code $-\infty + 1.74$ is still $-\infty$, so one such step would wipe out the whole window. And with such short training sequences, a missing step is probably just rare, not impossible. My default is:

| Case | Replaced by |
|---|---|
| $-\infty$ | $-10$ |
| $+\infty$ | $+10$ |
| $0/0$ | $0$ |

I chose ±10 because the normal cells are between about -1 and +3. A step that never happened still counts as strong evidence, but one step alone can't decide a window. 0/0 gets 0 because neither model has seen it, so it says nothing. The numbers can be changed (`--neg`, `--pos`, `--zero`). There are two other options: a small floor $\varepsilon$ used instead of a 0 probability (`--inf floor --eps 0.001`), or a pseudocount (`--mode pseudo`), which removes the zeros completely.

### 5. Scanning

A window of $w$ letters has $w - 1$ transitions:

$$
\text{score}(i) = \sum_{k=i}^{i+w-2} \text{LLM}_{\,S_k,\,S_{k+1}}
$$

A score above 0 means the window looks more like model +. Neighbouring windows above 0 are joined into regions.

| Function | What it does |
|---|---|
| `count_transitions` | counts every pair of neighbouring letters |
| `transition_matrix` | divides each count by its row total |
| `llm_cell` | $\log_2(p/b)$ and the replacement for $\pm\infty$ and 0/0 |
| `scan` | scores every window with the sum of its transitions |
| `regions_above` | joins neighbouring windows above the threshold |
| `draw` | draws the score line and shades the regions |

## Result

For S = s0 + s1 (61 letters, window 10, 52 windows):

- Windows 1 to 24 are all above 0, so positions 1 to 33 form one region that looks like model +. That is almost exactly where s0 is (1 to 28).
- After that the line drops below 0, where s1 is.
- Best window: CGATTCGATA at 7 to 16, score 26.84.
- Whole sequence: -58.75, so overall it looks more like model -.

How I replace infinity changes the result:

| Rule | Whole sequence | Best window |
|---|---|---|
| fixed ±10 | -58.75 | 26.84 |
| floor $\varepsilon = 10^{-6}$ | -124.09 | 44.70 |
| pseudocount +1 | +0.84 | 7.15 |

## Things I noticed

- The slide rounds 0.125 up to 0.13, so I round half up too. Otherwise A→A in b would be 0.12.
- 41 of the 52 windows contain at least one ±∞ step, so the number chosen for infinity matters a lot with training sequences this short.
- With the pseudocount, the whole sequence even switches from model - to model +.

## Questions I had for the professor

1. Which value do you use for ±∞ and for 0/0: a fixed number, a small floor, or a pseudocount?
2. The +∞ cell (G→A) only exists because s1 never has G followed by A. With longer training sequences, would most of the infinities disappear?
3. This is a first-order chain, where only the previous letter matters. Would a second-order chain (the previous two letters) find CpG islands better, or do we need much more training data for it?
4. How is the window size chosen for real CpG island searches? Is it related to the 200 bp in the usual CpG island definition?
