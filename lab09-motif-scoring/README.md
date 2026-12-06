# Lab 09 - Motif Scoring with a Log-Likelihood Matrix

## Task

I got 7 known copies of a motif, all 11 letters long. From them I build a count matrix, a frequency matrix and a log-likelihood matrix (LLM). Then I slide a window of 11 over a sequence S and score every window with the LLM.

```
Examples:            S = AGTCAATGGCTAAGCTAAGCCATTA
ATTCCGAAGTG
TACGCAATCGA
CGTGCTTACAG
GTAATCTGAGC
TGATCAGGCTA
GACCTAAGGAT
TCGATATGCCG
```

After that I turned it into a scanner. It takes a FASTA file with any set of examples, builds the matrices from it, and scans a whole genome. Every window score becomes one point of a line on a chart.

## Files

| File | What it does |
|---|---|
| `motif_scanner.py` | Builds the three matrices, scores every window of S or of a genome, prints the top windows and saves the score line as `scan.png` |
| `motif-scoring-lab.html` | Same thing in the browser: every matrix, any window step by step, the scan chart with zoom, top hits, both strands |
| `motifs.fasta` | The 7 examples from class as a FASTA file, to test the file upload |
| `scan.png` | Score line along the *Yersinia pestis* plasmid pPCP1, made by the script |

## How to run

```
python motif_scanner.py
python motif_scanner.py --mode exact
python motif_scanner.py --motifs motifs.fasta --genome ../genomes/NC_005816.fasta --both
python motif_scanner.py --seq ACGTACGTACGTAC --threshold 2
```

For the web version, open `motif-scoring-lab.html` in a browser.

## The idea

A motif is a short DNA "word" with a job, for example the spot where a protein binds to switch a gene on. Its copies are never exactly the same, so I can't search for one exact word. I summarise the known copies position by position, and then any piece of DNA of the same length can get a score.

## How it works

### 1. Count matrix

For every position $j$ I count how many of the $N = 7$ examples have each letter there. Every column adds up to 7.

### 2. Relative frequencies

$$
p_{b,j} = \frac{\text{count}_{b,j}}{N}
$$

In class $1/7$ was written as $0.14$, so a count of 4 gives $4 \times 0.14 = 0.56$. My "board" mode does the same, which is why my numbers match the board exactly.

### 3. Log-likelihood matrix

$$
\text{LLM}_{b,j} = \ln\left(\frac{p_{b,j}}{0.25}\right)
$$

0.25 is the chance of any letter in random DNA. A positive value means the letter is more common at that position than by chance, and a negative value means it is less common. If $p = 0$, then $\ln(0) = -\infty$. It is written as "-" and I count it as $-20$.

### 4. Scoring a window

$$
\text{score}(i) = \sum_{j=1}^{11} \text{LLM}_{\,S_{i+j-1},\,j}
$$

There are $\text{len}(S) - 11 + 1 = 15$ windows. The last one ends on the last letter of S. A score above 0 means the window looks more like the motif than like random DNA, and $e^{\text{score}}$ says how many times more likely.

| Function | What it does |
|---|---|
| `count_matrix` | counts each letter at each position |
| `frequency_matrix` | turns counts into probabilities (board / exact / pseudocount) |
| `llm_matrix` | $\ln(p / 0.25)$, with `None` for "-" |
| `window_score` | adds up the LLM values of one window |
| `scan` | scores every window, optionally on the reverse strand too |
| `draw_scan` | draws all the scores as a line |

## Result

| Window | Sequence | Score |
|---|---|---|
| S1 | AGTCAATGGCT | -19.16 |
| S4 | CAATGGCTAAG | -42.01 |
| **S7** | **TGGCTAAGCTA** | **3.80** |
| S12 | AAGCTAAGCCA | 2.04 |
| S11 | TAAGCTAAGCC | 0.66 |

Only 3 of the 15 windows are above 0. The best one is S7 at positions 7 to 17. It is about $e^{3.80} \approx 45$ times more likely to be a copy of the motif than random DNA.

On the plasmid pPCP1 (9,609 bp) the best window is TGCACAAGCAG at 124 to 134, with a score of 5.17.

## Things I noticed

- One letter that never appeared at its position (a "-") costs -20 and pulls the whole window far down. That's why the line has deep drops.
- With only 7 examples the matrix is loose, so random DNA often scores above 0. On the plasmid more than 2,000 windows pass 0 on both strands, so a real search needs a higher threshold.
- The pseudocount mode (+1 to every count) removes the "-" values completely, so no window is pushed down by one rare letter.

## Questions I had for the professor

1. How was -20 chosen for the "-" cells? Is there a rule, or is it just "much lower than any real value"?
2. With only 7 examples, many letters never appear at a position by chance. Is a pseudocount the usual fix in real tools?
3. Using 0.25 for every letter assumes random DNA. For a GC-rich genome, should the background come from the genome itself?
4. How do real tools decide the threshold for calling a hit when the scores of random DNA are already above 0?
