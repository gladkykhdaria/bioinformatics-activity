import argparse
import gzip
import math
import os

import matplotlib.pyplot as plt

EXAMPLES = ["ATTCCGAAGTG", "TACGCAATCGA", "CGTGCTTACAG", "GTAATCTGAGC",
            "TGATCAGGCTA", "GACCTAAGGAT", "TCGATATGCCG"]
S = "AGTCAATGGCTAAGCTAAGCCATTA"
BASES = "ACGT"
COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}


def trunc2(x):
    return math.trunc(x * 100) / 100


def read_fasta(path):
    opener = gzip.open if path.endswith(".gz") else open
    records, name = [], None
    with opener(path, "rt", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                name = line[1:]
                records.append([name, []])
            else:
                if not records:
                    records.append(["", []])
                records[-1][1].append(line.upper())
    return [(n, "".join(parts)) for n, parts in records]


def reverse_complement(seq):
    return "".join(COMPLEMENT.get(c, "N") for c in reversed(seq))


def count_matrix(seqs):
    length = len(seqs[0])
    return {b: [sum(1 for s in seqs if s[j] == b) for j in range(length)] for b in BASES}


def frequency(count, n, mode):
    if mode == "board":
        return round(count * trunc2(1 / n), 2)
    if mode == "pseudo":
        return (count + 1) / (n + 4)
    return count / n


def frequency_matrix(counts, n, mode):
    return {b: [frequency(c, n, mode) for c in counts[b]] for b in BASES}


def llm_matrix(freqs, background, mode):
    out = {}
    for b in BASES:
        row = []
        for p in freqs[b]:
            if p == 0:
                row.append(None)
            else:
                v = math.log(p / background)
                row.append(trunc2(v) if mode == "board" else v)
        out[b] = row
    return out


def window_score(window, llm, missing):
    total = 0.0
    for j, c in enumerate(window):
        if c not in BASES:
            return None
        v = llm[c][j]
        total += missing if v is None else v
    return total


def scan(seq, llm, length, missing, both):
    fwd, rev = [], []
    for i in range(len(seq) - length + 1):
        w = seq[i:i + length]
        fwd.append(window_score(w, llm, missing))
        if both:
            rev.append(window_score(reverse_complement(w), llm, missing))
    return fwd, rev


def fmt(v, mode):
    if v is None:
        return "-"
    return f"{v:.2f}" if mode == "board" else f"{v:.3f}"


def print_matrix(title, matrix, length, mode, as_int=False):
    print(f"\n{title}")
    print("      " + "".join(f"{j + 1:>8}" for j in range(length)))
    for b in BASES:
        cells = "".join(f"{(str(v) if as_int else fmt(v, mode)):>8}" for v in matrix[b])
        print(f"   {b}  {cells}")


def draw_scan(fwd, rev, threshold, best, title, path):
    fig, ax = plt.subplots(figsize=(12, 4.5))
    xs = range(1, len(fwd) + 1)
    ax.plot(xs, [float("nan") if v is None else v for v in fwd], color="#1f5fbf", lw=0.9, label="+ strand")
    if rev:
        ax.plot(xs, [float("nan") if v is None else v for v in rev], color="#b26b00", lw=0.7, alpha=0.8, label="- strand")
    ax.axhline(threshold, color="#1e8a4c", ls="--", lw=1.2, label=f"threshold {threshold}")
    if best:
        ax.plot(best[0] + 1, best[1], "o", color="#1e8a4c", ms=8)
        ax.annotate(f"best {best[1]:.2f} at {best[0] + 1}", (best[0] + 1, best[1]), textcoords="offset points",
                    xytext=(8, 6), fontsize=9, color="#1e8a4c")
    values = [v for v in fwd + rev if v is not None]
    if values:
        ax.set_ylim(max(min(values), threshold - 60), max(values) + 3)
    ax.set_xlabel("Window start position")
    ax.set_ylabel("Score (sum of LLM)")
    ax.set_title(title, fontsize=10)
    ax.grid(alpha=0.3)
    ax.legend(loc="lower right", fontsize=8)
    plt.tight_layout()
    plt.savefig(path, dpi=150)
    return fig


def main():
    p = argparse.ArgumentParser(description="Motif scanner with a log-likelihood matrix (PWM).")
    p.add_argument("--motifs", help="FASTA file with the set of examples (same length)")
    p.add_argument("--seq", default=S, help="sequence S to scan")
    p.add_argument("--genome", help="FASTA / .fna / .gz genome to scan instead of S")
    p.add_argument("--mode", choices=["board", "exact", "pseudo"], default="board")
    p.add_argument("--background", type=float, default=0.25)
    p.add_argument("--missing", type=float, default=-20, help="value used for '-' (never seen)")
    p.add_argument("--threshold", type=float, default=0)
    p.add_argument("--both", action="store_true", help="also scan the reverse strand")
    p.add_argument("--top", type=int, default=10)
    p.add_argument("--no-show", action="store_true")
    a = p.parse_args()

    seqs = [s for _, s in read_fasta(a.motifs)] if a.motifs else EXAMPLES
    length, n = len(seqs[0]), len(seqs)
    if any(len(s) != length for s in seqs):
        raise SystemExit("All examples must have the same length.")
    if a.genome:
        records = read_fasta(a.genome)
        name = records[0][0]
        seq = ("N" * length).join(s for _, s in records)
    else:
        name, seq = "typed sequence", a.seq.upper()

    print("=" * 70)
    print("MOTIF SCANNER (POSITION WEIGHT MATRIX)")
    print("=" * 70)
    print(f"Set of examples: {n} sequences of {length} letters, mode: {a.mode}")
    for k, s in enumerate(seqs[:20], 1):
        print(f"   {k:>2}. {s}")

    counts = count_matrix(seqs)
    freqs = frequency_matrix(counts, n, a.mode)
    llm = llm_matrix(freqs, a.background, a.mode)
    print_matrix("1. COUNT MATRIX", counts, length, a.mode, as_int=True)
    print_matrix("2. RELATIVE FREQUENCIES", freqs, length, a.mode)
    print_matrix(f"3. LOG-LIKELIHOOD MATRIX  ln(p / {a.background}),  '-' counted as {a.missing}", llm, length, a.mode)

    fwd, rev = scan(seq, llm, length, a.missing, a.both)
    print(f"\n4. SCAN: {name}, {len(seq):,} letters -> {len(fwd):,} windows")
    if len(fwd) <= 60:
        for i, s in enumerate(fwd):
            print(f"   S{i + 1:<3} {seq[i:i + length]}  {'skipped' if s is None else f'{s:8.2f}'}")

    hits = [(i, s, "+") for i, s in enumerate(fwd) if s is not None]
    hits += [(i, s, "-") for i, s in enumerate(rev) if s is not None]
    hits.sort(key=lambda h: -h[1])
    above = [h for h in hits if h[1] > a.threshold]
    print(f"\n5. TOP WINDOWS ({len(above):,} above the threshold {a.threshold})")
    for rank, (i, s, st) in enumerate(hits[:a.top], 1):
        w = seq[i:i + length] if st == "+" else reverse_complement(seq[i:i + length])
        print(f"   {rank:>2}. {i + 1:>8}-{i + length:<8} {st}  {w}  {s:7.2f}")

    best = hits[0] if hits else None
    if best:
        print(f"\nBest window: {best[0] + 1}-{best[0] + length} ({best[2]}) score {best[1]:.2f},"
              f" about {math.exp(best[1]):.1f} times more likely than random DNA")
    draw_scan(fwd, rev, a.threshold, best, f"Motif scores along {name[:60]}", "scan.png")
    print("Chart saved as scan.png")
    if not a.no_show:
        plt.show()


if __name__ == "__main__":
    main()
