# Lab 08 - Sequence Alignment and DNA Patterns

This lab has two parts:

- **Part 1:** aligning two DNA sequences with Needleman-Wunsch (right below)
- **Part 2:** DNA patterns from C+G % and information content ([jump to part 2](#part-2---dna-patterns))

# Part 1 - Needleman-Wunsch

## Task

Write an app that aligns two DNA sequences with the Needleman-Wunsch algorithm.

```
S1 = ACCGTGAAGCCAATAC
S2 = AGCGTGCAGCCAATAC
```

## Files

| File | What it does |
|---|---|
| `needleman_wunsch.py` | Fills the score matrix, traces back the path, prints the alignment and saves a picture of the matrix |
| `needleman-wunsch-lab.html` | Same thing in the browser. Fills the matrix one cell at a time, shows the calculation of any cell, animates the traceback |
| `alignment_matrix.png` | Picture of the matrix with the traceback path, made by the Python script |

## How to run

```
python needleman_wunsch.py
python needleman_wunsch.py --gap 0
python needleman_wunsch.py --s1 GATTACA --s2 GCATGCU --match 1 --mismatch -1 --gap -1
```

For the HTML version, open `needleman-wunsch-lab.html` in a browser.

## The idea

Aligning means writing two sequences one under the other so that the same letters line up. Where they differ, there is either a **mismatch** (a letter was replaced) or a **gap** (a letter was inserted or lost).

There are far too many ways to place the gaps to try them all. Needleman-Wunsch uses a table: each cell holds the best score for the beginnings of the two sequences, and every new cell is built from cells that are already filled. In computer science this is called dynamic programming.

## Scores

| | Score |
|---|---|
| Match | +1 |
| Mismatch | -1 |
| Gap | -1 |

## How it works

### 1. First row and first column

Aligning the first $i$ letters of S1 with nothing means $i$ gaps:

$$
M[i][0] = i \cdot \text{gap} \qquad M[0][j] = j \cdot \text{gap}
$$

### 2. Every other cell

There are only three ways to reach a cell, and I keep the best one:

$$
M[i][j] = \max
\begin{cases}
M[i-1][j-1] + s(S1_i, S2_j) & \text{diagonal: the two letters are put together} \\
M[i-1][j] + \text{gap} & \text{up: the letter from S1 faces a gap} \\
M[i][j-1] + \text{gap} & \text{left: the letter from S2 faces a gap}
\end{cases}
$$

where $s$ is +1 for a match and -1 for a mismatch.

### 3. Traceback

I start in the bottom-right corner, which holds the final score, and ask which of the three neighbours this value came from. I step there and write down the letters. I repeat this until the top-left corner. If there is a tie, I take the diagonal first, then up, then left.

| Function | What it does |
|---|---|
| `init_matrix` | Fills the first row and column with gap scores |
| `fill` | Fills every other cell with the best of diagonal, up and left. Also counts how many paths give the best score |
| `traceback` | Walks back from the bottom-right corner and builds the two aligned strings |
| `middle_line` | Writes `|` for a match, `.` for a mismatch and a space for a gap |

## Result

```
S1  ACCGTGAAGCCAATAC
    |.||||.|||||||||
S2  AGCGTGCAGCCAATAC
```

| | |
|---|---|
| Score | 12 |
| Matches | 14 |
| Mismatches | 2 (position 2: C/G, position 7: A/C) |
| Gaps | 0 |
| Identity | 14/16 = 87.5% |
| Equally good alignments | 1 |

Check: $14 \times (+1) + 2 \times (-1) = 12$, which is the value in the bottom-right corner of the matrix.

The traceback path goes straight along the diagonal, because no gaps were needed.

![matrix](alignment_matrix.png)

## What happens with other scores

| Match / mismatch / gap | Alignment | Score | Gaps | Equally good |
|---|---|---|---|---|
| +1 / -1 / -1 | no gaps, 2 mismatches | 12 | 0 | 1 |
| +1 / -1 / 0 | `A-CCGTG-AAGCCAATAC` over `AG-CGTGC-AGCCAATAC` | 14 | 4 | 9 |
| +1 / -1 / -2 | no gaps, 2 mismatches | 12 | 0 | 1 |

With gap = 0, a gap costs nothing but a mismatch costs -1. So the program would rather open two gaps than accept one mismatch, and there are 9 different alignments with the same best score. The algorithm is the same; only the scores change what "best" means.

## Things I noticed

- **Trying everything is impossible.** Two sequences of 16 letters can be aligned in 252,055,236,609 different ways. The matrix has only $17 \times 17 = 289$ cells and still finds the best one.
- **The two differences look like point mutations.** C→G at position 2 and A→C at position 7 are both transversions: a purine (A, G) is swapped with a pyrimidine (C, T). In real DNA transitions (A↔G, C↔T) happen more often, but my scoring treats every mismatch the same.
- **Ties.** When two directions give the same best value, the order I check them in decides which alignment I print. That's why I also count how many alignments are equally good.
- **Global alignment.** Needleman-Wunsch always aligns both sequences from the first letter to the last. That fits here, because they have the same length and are similar everywhere.

## Questions I had for the professor

1. My scoring gives the same penalty to every mismatch. Would it be more realistic to give transitions (A↔G, C↔T) a smaller penalty than transversions, like the substitution matrices used for proteins?
2. With a fixed gap score, one long gap of 3 letters costs the same as 3 separate gaps. In real DNA, one insertion of 3 letters is more likely than 3 separate ones. Is that why tools use a bigger penalty to open a gap and a smaller one to extend it?
3. The matrix needs $n \times m$ cells. For two genomes of millions of letters that is too much memory. How do tools like BLAST avoid filling the whole matrix?
4. When there are several equally good alignments, how do you decide which one is biologically correct?


---

# Part 2 - DNA Patterns

## Task

Write an app that makes DNA patterns from DNA sequences of gene promoters. For each sliding window, compute the C+G % and the information content. To check that it works:

1. Use `S = CGGACTGATCTATCT[A×27]CGTAGCATCTATCGATCTATCTAGCGATCTA...`
2. Use a sliding window of length 30.
3. Write a function for the C+G content. For S it must give about **29.27**.
4. Write a function for the information content. For S it must give about **27.53**.
5. Plot the pattern on a chart.
6. Compute the center of weight of the pattern.
7. Plot the center of each pattern on a second chart.
8. Take the DNA sequence of a promoter and make its pattern. Run PromKappa from GitHub and check that the pattern is the same.

## Files

| File | What it does |
|---|---|
| `part2_dna_patterns.py` | Checks the two functions on S, prints every window, computes the centers, saves `pattern.png` and `centers.png` |
| `dna-patterns-lab.html` | Same thing in the browser: a slider to move the window, the pattern chart, the centers chart, and a live comparison with the original code |
| `promoters.fasta` | Six human promoters (600 bp each, from -499 to +100), taken from the promoter file in the PromKappa repository |
| `pattern.png`, `centers.png` | Charts made by the Python script |

## How to run

```
python part2_dna_patterns.py
python part2_dna_patterns.py --promoter ACTB_1
python part2_dna_patterns.py --window 20
```

For the HTML version, open `dna-patterns-lab.html` in a browser.

## The two functions

**C+G content** of a window:

$$
CG = \frac{\#C + \#G}{\text{length}} \times 100
$$

**Information content** (the formula from the board). I compare the sequence $S = x_1 \dots x_{|S|}$ with itself shifted by $u$ letters and count how many letters line up:

$$
f(x_i, x_{i+u}) =
\begin{cases}
1 & \text{if } x_i = x_{i+u} \\
0 & \text{otherwise}
\end{cases}
$$

$$
IC(S) = 100 - \frac{1}{|S|-1} \sum_{u=1}^{|S|-1} \left( \frac{\sum_{i=1}^{|S|-u} f(x_i, x_{i+u})}{|S|-u} \times 100 \right)
$$

In simple words: the part after "100 -" is the average percentage of letters that match when the sequence is laid over a shifted copy of itself. A repetitive window like `AAAA...` matches itself everywhere, so its information content is close to 0. A mixed window matches itself only by chance (about 25%), so its information content is around 75.

**Center of weight** of a pattern with $n$ windows:

$$
\left( \frac{1}{n}\sum CG_k ,\ \frac{1}{n}\sum IC_k \right)
$$

## Checking the functions on S

The end of S was cut off on the board. I completed it as `...TCTACTACG`, which gives a length of 82.

| | My result | Board | |
|---|---|---|---|
| C+G % | **29.27** | 29.27 | matches |
| Information content | **70.55** | 27.53 | different |
| (without the "100 -") | 29.45 | | |

C+G matches exactly, so the length and the number of C and G letters are right. For the information content I checked three things:

1. I ran the original JavaScript function by the author of the method (from his GitHub) on the same S. It also gives **70.55**.
2. I read the original PromKappa code (Visual Basic, `Kappa.bas`). It is the same formula without the "100 -", and it gives **29.45** (29.43 with its rounding).
3. Neither gives 27.53.

So my formula is the same as the original. The difference must come from the sequence itself. Information content depends on the **order** of the letters, while C+G only counts them. So a few letters in a different order, for example in the part that was cut off, would change the information content but not the C+G. This is my first question for the professor.

## Result for S

53 windows of 30 letters. Center of weight: **C+G = 23.08, IC = 59.59**.

When the window moves into the 27 A's, both values drop: almost no C or G, and the window keeps matching itself. The lowest point has IC 26.29. When the window leaves the A's, the points climb back up to the right.

![pattern](pattern.png)

## Promoters and the second chart

| Promoter | Gene | Center C+G % | Center IC |
|---|---|---|---|
| TP53 | tumour suppressor p53 | 44.31 | 72.73 |
| HBB | hemoglobin beta | 45.21 | 73.78 |
| BRCA1 | breast cancer gene 1 | 57.86 | 72.35 |
| GAPDH | glycolysis enzyme | 63.15 | 71.69 |
| INS | insulin | 64.45 | 69.50 |
| ACTB | beta-actin | 69.70 | 68.47 |
| S (lab) | | 23.08 | 59.59 |

![centers](centers.png)

## Step 8: checking against PromKappa

PromKappa is a Windows program (`bin/PromKappa.exe` in the repository [Gagniuc/PromKappa-2.0-makes-Objective-Digital-Stains](https://github.com/Gagniuc/PromKappa-2.0-makes-Objective-Digital-Stains)). The same author also published the functions in JavaScript ([gagniuc/bioinformatics-html5-implementations](https://github.com/gagniuc/bioinformatics-html5-implementations), file `Objective Digital Stains.html`, window size 30).

I copied his two JavaScript functions unchanged and compared them with mine, window by window:

| Sequence | Windows compared | Different values |
|---|---|---|
| S | 53 | 0 |
| GAPDH promoter | 571 | 0 |

The only differences are in the last decimal, because his code rounds to 2 decimals. The web page has a button that does this comparison live for any sequence.

To check by hand: download the PromKappa repository, run `bin/PromKappa.exe`, paste the GAPDH promoter from `promoters.fasta`, use a window of 30, and compare the picture with `pattern.png`.

## Things I noticed

- **Housekeeping genes have GC-rich promoters.** GAPDH and ACTB are active in almost every cell, and their centers are at 63-70% C+G. HBB is only active in red blood cell precursors and sits at 45%.
- **But it's not a rule.** I expected insulin (INS), which is also active in only one cell type, to be on the left too, but its center is at 64%.
- **One point hides a lot.** The center squeezes 571 points into one. Two promoters could have the same center and very different clouds.
- **The window size matters.** With 10 letters the points jump around a lot. With 100 letters the cloud shrinks and the A-run in S almost disappears.

## Questions I had for the professor (part 2)

1. My C+G for S is exactly 29.27, but my information content is 70.55, not 27.53, and the author's own code gives the same 70.55. Is the S on the board maybe slightly different in the part I couldn't copy, or is 27.53 computed in another way?
2. Why does the information content use self-alignment (comparing the sequence with shifted copies of itself) and not, for example, Shannon entropy of the letter frequencies?
3. The housekeeping promoters (GAPDH, ACTB) are GC-rich, but insulin is GC-rich too. Is the C+G % enough to tell housekeeping and tissue-specific promoters apart, or do you need the whole pattern?
4. How was the window length of 30 chosen? Is it related to the size of the binding sites of the proteins that read promoters?
