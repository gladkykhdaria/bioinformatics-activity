# Bioinformatics Lab Activity

**National University of Science and Technology POLITEHNICA Bucharest**  
Faculty of Engineering in Foreign Languages (FILS)

Bioinformatics laboratory activity  
Professor: **Paul Gagniuc**  
Student: Daria Gladkykh

All my bioinformatics labs, one folder per lab. You need Python 3.10+ and
matplotlib for the .py files (`pip install matplotlib`). The .html files just
open in a browser (Chrome, Edge or Firefox), no installation needed.
Every lab from 04 on has its own README with the theory, the formulas and my results.

https://gladkykh-bioinf-labs.web.app


## Labs

| Lab | Topic | Short description |
|---|---|---|
| 02 | Translation | DNA → mRNA → protein, with different ways to handle stop codons |
| 03 | Codon frequency | How often each codon appears in a genome (sliding window of 3) |
| 04 | Genome assembly | Cut a genome into random reads and rebuild it from the overlaps |
| 05 | Electrophoresis and repeats | Simulated gel for random fragments, and tandem repeat detection |
| 06 | Transposons | Make artificial DNA with transposons, then find where each one starts and ends |
| 07 | Restriction enzymes | Cut DNA with 5 enzymes, show the fragments on a gel, plus nested/overlapping transposons |
| 08 | Alignment and DNA patterns | Needleman-Wunsch alignment, and C+G % / information content patterns of promoters |
| 09 | Motif scoring | Count, frequency and log-likelihood matrices from a set of motif examples, then scan a whole genome with them |
| 10 | Markov chains | Transition matrices from two sequences (model + and model -), log₂(p/b) matrix, scan a sequence to find regions like model + |
| 11 | Transition probabilities | Count transitions, probability matrix, stochastic machines (2, 3, 4 states), Markov chain after n steps, absorbing state B |
| 12 | Markov generator | Turn the transition matrix into a generator (random numbers 1-10 pick the next state), compare INPUT and OUT, convert measured values into states with f(n) and D(i) |

## Folder

```
bioinformatics-activity/
├── app/
│   └── virus-diet-lab.html          main app: double-click to open
├── lab02-translation/
│   ├── gene_translator_simple.py    DNA -> mRNA -> protein table (simple)
│   ├── stop_codon_options.py        6 ways to handle stop codons
│   ├── gene_translator.py           full version with region, frame, strand options
│   └── codon-translator.html        the same translator as a web page
├── lab03-codon-frequency/
│   └── codon_frequency.py           codon frequency with a sliding window of 3
├── lab04-genome-assembly/
│   ├── genome_assembly.py           20,000 random reads -> rebuild the genome
│   └── genome-assembly-lab.html     same thing with charts: double-click to open
├── lab05-electrophoresis-repeats/
│   ├── ex1_gel_electrophoresis.py   10 random fragments -> simulated gel (gel.png)
│   ├── ex2_tandem_repeats.py        repeats with a 3-5 base unit, 6-10 bases long
│   └── gel-repeats-lab.html         both exercises with visuals: double-click to open
├── lab06-transposons/
│   ├── ex1_make_sequence.py         artificial DNA with 3-4 transposons + answer key
│   ├── ex2_detect_transposons.py    finds start/end of each transposon
│   └── transposon-finder.html       both parts with map and accuracy test
├── lab07-restriction-enzymes/
│   ├── restriction_digest.py        part 1: 5 enzymes, cuts, positions, fragments, gel
│   ├── restriction-digest-lab.html  part 1: every function step by step, map and gel
│   ├── part2_make_transposons.py    part 2: random DNA with nested/overlapping transposons
│   ├── part2_detect_transposons.py  part 2: finds position and length of each transposon
│   └── transposon-cases-lab.html    part 2: arc map, functions step by step, accuracy test
├── lab08-sequence-alignment/
│   ├── needleman_wunsch.py          part 1: score matrix, traceback, alignment picture
│   ├── needleman-wunsch-lab.html    part 1: matrix filled cell by cell, animated traceback
│   ├── part2_dna_patterns.py        part 2: C+G % and information content per window
│   ├── dna-patterns-lab.html        part 2: pattern charts and promoter comparison
│   └── promoters.fasta              part 2: promoter sequences (GAPDH, ACTB, ...)
├── lab09-motif-scoring/
│   ├── motif_scanner.py             count / frequency / log-likelihood matrix, scan S or a genome
│   ├── motif-scoring-lab.html       every matrix, any window step by step, genome scan chart
│   └── motifs.fasta                 the 7 motif examples from class
├── lab10-markov-chains/
│   ├── markov_llm.py                transition matrices p and b, LLM = log2(p/b), scan
│   └── markov-chain-lab.html        counts, graphs, infinity handling, window steps, scan chart
├── lab11-transition-probabilities/
│   ├── markov_states.py             counts, P as fractions, stochastic check, Markov chain, absorbing state
│   └── transition-probability-lab.html   step-by-step counting, diagrams, random machines, chain charts
├── lab12-markov-generator/
│   ├── markov_generator.py          N and P, 1-10 regions, generator run, INPUT vs OUT, values to states
│   └── markov-generator-lab.html    step-by-step generator, lines 1-10, converter S -> S', formula D(i)
└── genomes/
    ├── GCF_000907355.1_ViralProj202889_genomic.fna.gz   Ageratum yellow vein China virus (2,739 nt)
    └── NC_005816.fasta                                  Yersinia pestis plasmid pPCP1 (9,609 nt)
```

## How to run

**Virus Diet Lab (app)**
Double-click `app/virus-diet-lab.html`. It opens with the sample virus loaded.
To use another genome, click "Choose File" and pick one from `genomes/`
(or any FASTA / .fna.gz from NCBI). Tabs: Diet analysis, Codon frequency,
Genes, Translator, How it works.

**Lab 02: translation**
```
cd lab02-translation
python gene_translator_simple.py
```
Input: `GCCATGAAAGCTTTCGGTTGGCACTAAGCA` -> `Met-Lys-Ala-Phe-Gly-Trp-His`

```
python stop_codon_options.py
```
Input 1: `ATGAAATTTTAAGGATGCCCGGGTGA`
Input 2 (mutation check): `ATGAAATAGTAAGGATGCCCGGGTGA` or press Enter

**Lab 03: codon frequency**
```
cd lab03-codon-frequency
python codon_frequency.py ../genomes/GCF_000907355.1_ViralProj202889_genomic.fna.gz
```
Works with .fasta, .fna and .gz. Top codon for the virus: TTT (91 times, 3.32%).

**Lab 04: genome assembly**
```
cd lab04-genome-assembly
python genome_assembly.py
```
Uses the lab virus by default. Options: `--reads 60` (see gaps appear),
`--min 100 --max 150`, `--overlap 30`, `--seed 7`, or pass another genome file.
Expected with defaults: 1 contig, 2,739 nt, 100% identical.
Or double-click `genome-assembly-lab.html` for the visual version.

**Lab 09: motif scoring**
```
cd lab09-motif-scoring
python motif_scanner.py
python motif_scanner.py --motifs motifs.fasta --genome ../genomes/NC_005816.fasta --both
```
Class example: S4 = -42.01, best window S7 = 3.80. Or double-click `motif-scoring-lab.html`.

**Lab 10: Markov chains**
```
cd lab10-markov-chains
python markov_llm.py
python markov_llm.py --inf floor --eps 0.000001
python markov_llm.py --genome ../genomes/NC_005816.fasta
```
Scans s0 + s1 by default: the s0 part scores above 0 (model +), the s1 part below.
Or double-click `markov-chain-lab.html`.

**Lab 11: transition probabilities and Markov chains**
```
cd lab11-transition-probabilities
python markov_states.py
python markov_states.py --seq ATGCTATGGABBBBB --steps 40
```
Board S₁ = ATTCGAATCCATTAG and S₂ = ATGCTATGGABBBBB (B is an absorbing state).
Or double-click `transition-probability-lab.html`.

**Lab 12: Markov generator**
```
cd lab12-markov-generator
python markov_generator.py
python markov_generator.py --random 30
```
S = ABBDCADBCA, start A, numbers 7 6 5 2 1 3 5 4 6 4 9 2 1 4 5 → OUT = ADCABBBCADBDBBCA.
Values 23 45 61 72 54 68 79 29 36 31 → S′ = ABCDCDDAAA = 1234344111.
Or double-click `markov-generator-lab.html`.

## Getting more genomes

NCBI RefSeq: https://ftp.ncbi.nlm.nih.gov/genomes/refseq/
Open viral/ (or bacteria/), pick an organism, go to latest_assembly_versions/,
and download the file ending in `_genomic.fna.gz`. No need to unzip it.

## Note on the diet idea

The diet analysis is a classroom thought experiment. Viruses build their
proteins inside your cells from your own amino acid supply, so changing what
you eat doesn't starve them. The app explains this on the Diet analysis tab.
