import argparse
import gzip
import math

import matplotlib.pyplot as plt

S0 = "ACGTATCGATTCGATATCATACACGTAT"
S1 = "ACGTAATCCTATCTTACTATTCTACTCAGTCCC"
BASES = "ACGT"


def r2(x):
    return math.floor(x * 100 + 0.5 + 1e-9) / 100


def read_fasta(path):
    opener = gzip.open if path.endswith(".gz") else open
    records = []
    with opener(path, "rt", encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                records.append([line[1:], []])
            else:
                if not records:
                    records.append(["", []])
                records[-1][1].append(line.upper())
    return [(n, "".join(parts)) for n, parts in records]


def count_transitions(seqs):
    counts = {f: {t: 0 for t in BASES} for f in BASES}
    for s in seqs:
        for a, b in zip(s, s[1:]):
            if a in BASES and b in BASES:
                counts[a][b] += 1
    return counts


def transition_matrix(counts, mode):
    matrix = {}
    for f in BASES:
        n = sum(counts[f].values())
        row = {}
        for t in BASES:
            if mode == "pseudo":
                row[t] = (counts[f][t] + 1) / (n + 4)
            elif n == 0:
                row[t] = 0.0
            else:
                row[t] = r2(counts[f][t] / n) if mode == "slide" else counts[f][t] / n
        matrix[f] = row
    return matrix


def log(x, base):
    return math.log2(x) if base == "2" else math.log(x)


def llm_cell(p, b, cfg):
    if p == 0 and b == 0:
        return "0/0", cfg.zero
    if p == 0 or b == 0:
        kind = "-inf" if p == 0 else "+inf"
        if cfg.inf == "floor":
            v = log((p or cfg.eps) / (b or cfg.eps), cfg.base)
            return kind, r2(v) if cfg.mode == "slide" else v
        return kind, cfg.neg if p == 0 else cfg.pos
    v = log(p / b, cfg.base)
    return "num", r2(v) if cfg.mode == "slide" else v


def llm_matrix(p, b, cfg):
    return {f: {t: llm_cell(p[f][t], b[f][t], cfg) for t in BASES} for f in BASES}


def transition_scores(seq, llm):
    return [llm[a][b][1] if a in BASES and b in BASES else None for a, b in zip(seq, seq[1:])]


def scan(seq, llm, window):
    steps = transition_scores(seq, llm)
    scores = []
    for i in range(len(seq) - window + 1):
        part = steps[i:i + window - 1]
        scores.append(None if None in part else sum(part))
    return steps, scores


def regions_above(scores, threshold, window):
    regions, cur = [], None
    for i, s in enumerate(scores):
        if s is not None and s > threshold:
            if cur and i == cur["last"] + 1:
                cur["last"] = i
                if s > cur["max"]:
                    cur["max"], cur["at"] = s, i
            else:
                cur = {"first": i, "last": i, "max": s, "at": i}
                regions.append(cur)
        else:
            cur = None
    for r in regions:
        r["start"], r["end"] = r["first"] + 1, r["last"] + window
    return regions


def show(kind, v, mode):
    if kind == "num":
        return f"{v:.2f}" if mode == "slide" else f"{v:.3f}"
    label = {"0/0": "0/0", "-inf": "-inf", "+inf": "+inf"}[kind]
    return f"{label}>{v:.2f}" if isinstance(v, float) and not float(v).is_integer() else f"{label}>{v:g}"


def print_table(title, rows, cell):
    print(f"\n{title}")
    print("  f\\t " + "".join(f"{t:>12}" for t in BASES))
    for f in BASES:
        print(f"   {f}  " + "".join(f"{cell(rows[f][t]):>12}" for t in BASES))


def draw(scores, regions, threshold, best, window, title, path):
    fig, ax = plt.subplots(figsize=(12, 4.5))
    xs = range(1, len(scores) + 1)
    ys = [float("nan") if v is None else v for v in scores]
    for r in regions:
        ax.axvspan(r["first"] + 1, r["last"] + 1, color="#1e8a4c", alpha=0.12, lw=0)
    ax.plot(xs, ys, color="#1f5fbf", lw=1.2 if len(scores) < 500 else 0.7, marker="o" if len(scores) <= 120 else None, ms=3)
    ax.axhline(threshold, color="#1e8a4c", ls="--", lw=1.2, label=f"threshold {threshold}")
    if best:
        ax.plot(best[0] + 1, best[1], "o", color="#c0392b", ms=8)
        ax.annotate(f"best {best[1]:.2f} at {best[0] + 1}", (best[0] + 1, best[1]), textcoords="offset points",
                    xytext=(8, 6), fontsize=9, color="#c0392b")
    ax.set_xlabel(f"Window start position (window = {window} letters)")
    ax.set_ylabel("Score (sum of LLM)")
    ax.set_title(title, fontsize=10)
    ax.grid(alpha=0.3)
    ax.legend(loc="lower right", fontsize=8)
    plt.tight_layout()
    plt.savefig(path, dpi=150)
    return fig


def main():
    p = argparse.ArgumentParser(description="Markov chain log-likelihood matrix: two models, scan a sequence.")
    p.add_argument("--s0", default=S0, help="training sequence for model + (observed)")
    p.add_argument("--s1", default=S1, help="training sequence for model - (expected)")
    p.add_argument("--s0-file", help="FASTA with the model + training sequences")
    p.add_argument("--s1-file", help="FASTA with the model - training sequences")
    p.add_argument("--seq", help="sequence to scan (default: s0 + s1 joined)")
    p.add_argument("--genome", help="FASTA / .fna / .gz genome to scan")
    p.add_argument("--window", type=int, default=10)
    p.add_argument("--mode", choices=["slide", "exact", "pseudo"], default="slide")
    p.add_argument("--base", choices=["2", "e"], default="2")
    p.add_argument("--inf", choices=["fixed", "floor"], default="fixed", help="how to replace +-infinity")
    p.add_argument("--neg", type=float, default=-10, help="value for -inf (p = 0)")
    p.add_argument("--pos", type=float, default=10, help="value for +inf (b = 0)")
    p.add_argument("--zero", type=float, default=0, help="value for 0/0")
    p.add_argument("--eps", type=float, default=0.001, help="floor used instead of a 0 probability")
    p.add_argument("--threshold", type=float, default=0)
    p.add_argument("--no-show", action="store_true")
    cfg = p.parse_args()

    plus = [s for _, s in read_fasta(cfg.s0_file)] if cfg.s0_file else [cfg.s0.upper()]
    minus = [s for _, s in read_fasta(cfg.s1_file)] if cfg.s1_file else [cfg.s1.upper()]
    if cfg.genome:
        records = read_fasta(cfg.genome)
        name, seq = records[0][0], "N".join(s for _, s in records)
    else:
        name, seq = ("typed sequence", cfg.seq.upper()) if cfg.seq else ("s0 + s1", "".join(plus) + "".join(minus))

    print("=" * 70)
    print("MARKOV CHAIN LOG-LIKELIHOOD MATRIX")
    print("=" * 70)
    print(f"s0 (model +): {plus[0][:60]}{'...' if len(plus[0]) > 60 else ''}")
    print(f"s1 (model -): {minus[0][:60]}{'...' if len(minus[0]) > 60 else ''}")
    print(f"mode {cfg.mode}, log base {cfg.base}, window {cfg.window}")

    cp, cb = count_transitions(plus), count_transitions(minus)
    print_table("1. TRANSITION COUNTS IN s0 (D+)", cp, str)
    print_table("   TRANSITION COUNTS IN s1 (D-)", cb, str)
    pm, bm = transition_matrix(cp, cfg.mode), transition_matrix(cb, cfg.mode)
    fmt = (lambda x: f"{x:.2f}") if cfg.mode == "slide" else (lambda x: f"{x:.3f}")
    print_table("2. MATRIX p = counts(D+_ft) / counts(N+_f)", pm, fmt)
    print_table("   MATRIX b = counts(D-_ft) / counts(N-_f)", bm, fmt)

    llm = llm_matrix(pm, bm, cfg)
    lg = "log2" if cfg.base == "2" else "ln"
    print_table(f"3. LLM = {lg}(p / b)", llm, lambda c: show(c[0], c[1], cfg.mode))
    if cfg.mode == "pseudo":
        print("   Pseudocount: no zeros, nothing to replace.")
    elif cfg.inf == "floor":
        print(f"   Infinity rule: a probability of 0 is replaced by eps = {cfg.eps}; 0/0 -> {cfg.zero}")
    else:
        print(f"   Infinity rule: -inf -> {cfg.neg}, +inf -> {cfg.pos}, 0/0 -> {cfg.zero}")

    steps, scores = scan(seq, llm, cfg.window)
    print(f"\n4. SCAN: {name}, {len(seq):,} letters -> {len(scores):,} windows of {cfg.window}")
    if len(scores) <= 80:
        for i, s in enumerate(scores):
            print(f"   W{i + 1:<3} {seq[i:i + cfg.window]}  {'skipped' if s is None else f'{s:8.2f}'}")

    valid = [(i, s) for i, s in enumerate(scores) if s is not None]
    best = max(valid, key=lambda x: x[1]) if valid else None
    regions = regions_above(scores, cfg.threshold, cfg.window)
    total = sum(v for v in steps if v is not None)
    print(f"\n5. REGIONS THAT LOOK LIKE MODEL + (score > {cfg.threshold}): {len(regions)}")
    for k, r in enumerate(sorted(regions, key=lambda r: -r["max"])[:15], 1):
        print(f"   {k:>2}. {r['start']:>8}-{r['end']:<8} {r['end'] - r['start'] + 1:>6} bp   best {r['max']:.2f} at {r['at'] + 1}")

    print(f"\nWhole sequence score: {total:.2f} -> looks more like model {'+ (s0)' if total > cfg.threshold else '- (s1)'}")
    if best:
        print(f"Best window: {best[0] + 1}-{best[0] + cfg.window} {seq[best[0]:best[0] + cfg.window]} score {best[1]:.2f}")
    draw(scores, regions, cfg.threshold, best, cfg.window, f"Markov chain scores along {name[:60]}", "scan.png")
    print("Chart saved as scan.png")
    if not cfg.no_show:
        plt.show()


if __name__ == "__main__":
    main()
