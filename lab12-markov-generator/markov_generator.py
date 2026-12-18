import argparse
import math
import random
from fractions import Fraction

import matplotlib.pyplot as plt

S = "ABBDCADBCA"
NUMBERS = [7, 6, 5, 2, 1, 3, 5, 4, 6, 4, 9, 2, 1, 4, 5]
VALUES = [23, 45, 61, 72, 54, 68, 79, 29, 36, 31]
STATES = "ABCD"
COLORS = ["#1f5fbf", "#1e8a4c", "#b26b00", "#c0392b", "#7b3fb5", "#0e7c86", "#a8326e", "#6b5b00"]


def count_matrix(seq, states):
    n = [[0] * len(states) for _ in states]
    for a, b in zip(seq, seq[1:]):
        n[states.index(a)][states.index(b)] += 1
    return n


def probability_matrix(counts):
    return [[Fraction(c, sum(row)) if sum(row) else Fraction(0) for c in row] for row in counts]


def next_state(row, x, top=10):
    acc = Fraction(0)
    last = None
    for j, p in enumerate(row):
        if p > 0:
            acc += p
            last = j
            if Fraction(x, top) <= acc:
                return j
    return last


def regions(row, top=10):
    out = {}
    for x in range(1, top + 1):
        out.setdefault(next_state(row, x, top), []).append(x)
    return out


def generate(p, states, start, numbers):
    seq = [states.index(start)]
    log = []
    for x in numbers:
        cur = seq[-1]
        nxt = next_state(p[cur], x)
        log.append((states[cur], x, states[nxt]))
        seq.append(nxt)
    return "".join(states[i] for i in seq), log


def composition(seq, states):
    return {s: seq.count(s) for s in states}


def span(nums):
    return f"{nums[0]}-{nums[-1]}" if len(nums) > 1 else str(nums[0])


def frac(v):
    return str(v.numerator) if v.denominator == 1 else f"{v.numerator}/{v.denominator}"


def to_states(values, n):
    lo, hi = min(values), max(values)
    f = (hi - lo) / n
    letters = "ABCDEFGHIJ"[:n]
    rows = []
    for s in values:
        d_max = (s - hi) / f
        digit = min(n, math.floor(d_max + 1e-9) + n + 1)
        rows.append((s, d_max, math.ceil(d_max - 1e-9), math.floor(d_max + 1e-9), digit, letters[digit - 1]))
    return lo, hi, f, rows


def plot_composition(seq_in, seq_out, states, path):
    ci, co = composition(seq_in, states), composition(seq_out, states)
    xs = range(len(states))
    fig, ax = plt.subplots(figsize=(7, 4))
    ax.bar([x - 0.2 for x in xs], [ci[s] / len(seq_in) * 100 for s in states], 0.38, color=COLORS[:len(states)], alpha=0.4, label="INPUT")
    ax.bar([x + 0.2 for x in xs], [co[s] / len(seq_out) * 100 for s in states], 0.38, color=COLORS[:len(states)], label="OUT")
    ax.set_xticks(list(xs))
    ax.set_xticklabels(states)
    ax.set_ylabel("% of the sequence")
    ax.set_title(f"INPUT {seq_in} vs OUT {seq_out}", fontsize=9)
    ax.legend()
    ax.grid(axis="y", alpha=0.3)
    plt.tight_layout()
    plt.savefig(path, dpi=130)


def plot_values(values, n, path):
    lo, hi, f, rows = to_states(values, n)
    fig, ax = plt.subplots(figsize=(9, 4.5))
    for k in range(n):
        ax.axhspan(lo + k * f, lo + (k + 1) * f, color=COLORS[k % len(COLORS)], alpha=0.08)
        ax.text(len(values) + 0.6, lo + (k + 0.5) * f, "ABCDEFGHIJ"[k], color=COLORS[k % len(COLORS)], fontsize=14, fontweight="bold", va="center")
    for k in range(n + 1):
        ax.axhline(lo + k * f, color="#16202c", lw=0.8)
    xs = range(1, len(values) + 1)
    ax.plot(xs, values, color="#16202c", lw=1.2)
    for x, (s, *_, letter) in zip(xs, rows):
        ax.plot(x, s, "x", color=COLORS["ABCDEFGHIJ".index(letter) % len(COLORS)], ms=9, mew=2)
        ax.annotate(f"{s:g}", (x, s), textcoords="offset points", xytext=(6, 5), fontsize=8)
    ax.set_yticks([lo + k * f for k in range(n + 1)])
    ax.set_xticks(list(xs))
    ax.set_xlim(0.5, len(values) + 1.2)
    ax.set_xlabel("x = position in S")
    ax.set_ylabel("y = value")
    ax.set_title(f"f({n}) = (max - min) : {n} = {f:g}", fontsize=10)
    plt.tight_layout()
    plt.savefig(path, dpi=130)


def main():
    ap = argparse.ArgumentParser(description="Markov chain generator and value-to-state conversion.")
    ap.add_argument("--seq", default=S)
    ap.add_argument("--start", default="A")
    ap.add_argument("--numbers", nargs="*", type=int, default=NUMBERS)
    ap.add_argument("--random", type=int, help="use this many random numbers 1-10 instead")
    ap.add_argument("--values", nargs="*", type=float, default=VALUES)
    ap.add_argument("--states", type=int, default=4)
    ap.add_argument("--no-show", action="store_true")
    a = ap.parse_args()

    seq = a.seq.upper()
    numbers = [random.randint(1, 10) for _ in range(a.random)] if a.random else a.numbers

    print("=" * 70)
    print(f"1. TRANSITION MATRIX FROM S = {seq}")
    print("=" * 70)
    print("Pairs: " + " ".join(x + y for x, y in zip(seq, seq[1:])))
    n = count_matrix(seq, STATES)
    p = probability_matrix(n)
    print("\n  N      " + "".join(f"{s:>7}" for s in STATES) + "    sum")
    for s, row in zip(STATES, n):
        print(f"  {s}      " + "".join(f"{c:>7}" for c in row) + f"{sum(row):>7}")
    print("\n  P      " + "".join(f"{s:>7}" for s in STATES))
    for s, row in zip(STATES, p):
        print(f"  {s}      " + "".join(f"{frac(v):>7}" for v in row))

    print("\n2. EACH ROW AS A LINE FROM 1 TO 10 (number x -> x/10 on the line)")
    for s, row in zip(STATES, p):
        r = regions(row)
        print(f"  {s}: " + ",  ".join(f"{STATES[j]} = {span(v)}" for j, v in sorted(r.items())))

    print(f"\n3. GENERATOR: start {a.start}, numbers {' '.join(map(str, numbers))}")
    out, log = generate(p, STATES, a.start, numbers)
    for k, (cur, x, nxt) in enumerate(log, 1):
        print(f"  step {k:>2}: {cur}, number {x:>2} -> {nxt}")
    print(f"  OUT = {out}")

    print("\n4. INPUT vs OUT")
    ci, co = composition(seq, STATES), composition(out, STATES)
    for s in STATES:
        print(f"  {s}:  INPUT {ci[s]} : {len(seq)} = {ci[s] / len(seq) * 100:6.2f}%     OUT {co[s]} : {len(out)} = {co[s] / len(out) * 100:6.2f}%")
    plot_composition(seq, out, STATES, "input_vs_out.png")

    print("\n5. FROM VALUES TO STATES")
    lo, hi, f, rows = to_states(a.values, a.states)
    print(f"  S = {', '.join(f'{v:g}' for v in a.values)}")
    print(f"  max(S) = {hi:g}, min(S) = {lo:g}, f({a.states}) = ({hi:g} - {lo:g}) : {a.states} = {f:g}")
    for k in range(a.states):
        print(f"  state {'ABCDEFGHIJ'[k]}: {lo + k * f:g} to {lo + (k + 1) * f:g}")

    print(f"\n6. DIRECT FORMULA D(i) = (s(i) - max(S')) : f({a.states}),  max(S') = top of the highest state = {hi:g}")
    print("   s(i)     D(i)   round up   round down   digit   state")
    for s, d, up, down, digit, letter in rows:
        print(f"  {s:>5g}  {d:>7.2f}  {up:>8}  {down:>10}  {digit:>6}  {letter:>6}")
    print(f"  S' (digits)  = {''.join(str(r[4]) for r in rows)}")
    print(f"  S' (letters) = {''.join(r[5] for r in rows)}")
    plot_values(a.values, a.states, "values_to_states.png")
    print("\nCharts saved as input_vs_out.png and values_to_states.png")
    if not a.no_show:
        plt.show()


if __name__ == "__main__":
    main()
