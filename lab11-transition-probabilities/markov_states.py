import argparse
import random
from fractions import Fraction

import matplotlib.pyplot as plt

S1 = "ATTCGAATCCATTAG"
S2 = "ATGCTATGGABBBBB"
BOARD4 = [[0.6, 0.2, 0.2, 0.0], [0.0, 0.2, 0.8, 0.0], [0.5, 0.0, 0.0, 0.5], [0.5, 0.5, 0.0, 0.0]]
BOARD2 = {
    "Machine 1": [[0, 1], [0, 0]],
    "Machine 2": [[0, 1], [1, 0]],
    "Machine 3": [[0, 1], [0.5, 0.5]],
    "Machine 4": [[0.5, 0.5], [0.5, 0.5]],
}
COLORS = ["#1e8a4c", "#c0392b", "#b26b00", "#1f5fbf", "#7b3fb5"]


def alphabet_for(seq):
    return "ATGC" + "".join(sorted(set(seq) - set("ATGC")))


def count_matrix(seq, states):
    n = [[0] * len(states) for _ in states]
    for a, b in zip(seq, seq[1:]):
        n[states.index(a)][states.index(b)] += 1
    return n


def probability_matrix(counts):
    p = []
    for row in counts:
        total = sum(row)
        p.append([Fraction(c, total) if total else Fraction(0) for c in row])
    return p


def is_stochastic(p):
    sums = [float(sum(r)) for r in p]
    rows_ok = all(abs(s - 1) < 1e-9 for s in sums)
    random_choice = any(0 < float(v) < 1 for r in p for v in r)
    if not rows_ok:
        return False, sums, "not stochastic: some rows do not add up to 1"
    if not random_choice:
        return True, sums, "rows add up to 1, but every step is fixed (no randomness)"
    return True, sums, "stochastic"


def absorbing_states(p, states):
    return [states[i] for i in range(len(p)) if p[i][i] == 1]


def markov(p, start, steps):
    v = [float(x) for x in start]
    out = [v]
    for _ in range(steps):
        v = [sum(v[i] * float(p[i][j]) for i in range(len(v))) for j in range(len(v))]
        out.append(v)
    return out


def steps_to_absorb(p, states, target):
    t = states.index(target)
    rest = [i for i in range(len(states)) if i != t]
    m = [[(1 if i == j else 0) - float(p[i][j]) for j in rest] + [1.0] for i in rest]
    k = len(m)
    for c in range(k):
        piv = max(range(c, k), key=lambda r: abs(m[r][c]))
        if abs(m[piv][c]) < 1e-12:
            return None
        m[c], m[piv] = m[piv], m[c]
        for r in range(k):
            if r != c:
                f = m[r][c] / m[c][c]
                m[r] = [a - f * b for a, b in zip(m[r], m[c])]
    return {states[i]: m[k_][k] / m[k_][k_] for k_, i in enumerate(rest)}


def random_machine(n=4):
    three = random.randrange(n)
    rows = []
    for i in range(n):
        k = 3 if i == three else random.randint(1, n)
        cols = random.sample(range(n), k)
        cuts = sorted(random.sample(range(1, 10), k - 1))
        parts = [(b - a) / 10 for a, b in zip([0] + cuts, cuts + [10])]
        row = [0.0] * n
        for c, v in zip(cols, parts):
            row[c] = v
        rows.append(row)
    return rows


def frac(v):
    v = Fraction(v).limit_denominator(1000)
    return str(v.numerator) if v.denominator == 1 else f"{v.numerator}/{v.denominator}"


def print_matrix(title, m, states, fmt):
    print(f"\n{title}")
    print("  from\\to " + "".join(f"{s:>10}" for s in states) + f"{'sum':>10}")
    for s, row in zip(states, m):
        print(f"     {s}    " + "".join(f"{fmt(v):>10}" for v in row) + f"{fmt(sum(row)):>10}")


def analyse_sequence(seq, steps, start_state, plot_name):
    states = alphabet_for(seq)
    print("=" * 72)
    print(f"SEQUENCE {seq}  ({len(seq)} letters, {len(seq) - 1} transitions, states {', '.join(states)})")
    print("=" * 72)
    print("Pairs: " + " ".join(a + b for a, b in zip(seq, seq[1:])))
    n = count_matrix(seq, states)
    print_matrix("1. COUNT MATRIX N", n, states, str)
    p = probability_matrix(n)
    print("\n2. p(i,j) = N(i,j) / sum over k of N(i,k)")
    for s, row, nrow in zip(states, p, n):
        total = sum(nrow)
        parts = ", ".join(f"p({s},{t}) = {c}/{total}" for t, c in zip(states, nrow) if c)
        print(f"   row {s}: sum = {' + '.join(map(str, nrow))} = {total}   {parts if total else 'never followed by a letter'}")
    print_matrix("   PROBABILITY MATRIX P", p, states, frac)
    ok, _, verdict = is_stochastic(p)
    print(f"\n3. Verdict: {verdict}")
    absorbing = absorbing_states(p, states)
    if absorbing:
        print(f"   Absorbing state(s): {', '.join(absorbing)}  (p = 1 to itself, the machine never leaves)")
    start = [1 if s == start_state else 0 for s in states]
    traj = markov(p, start, steps)
    print(f"\n4. MARKOV CHAIN from {start_state}: pi0 = {tuple(start)}, pi(n+1) = pi(n) . P")
    print("   n  " + "".join(f"{'P(' + s + ')':>9}" for s in states))
    for k, v in enumerate(traj):
        if k <= 6 or k == steps or k % 10 == 0:
            print(f"  {k:>2}  " + "".join(f"{x:>9.4f}" for x in v))
    if absorbing and ok:
        t = steps_to_absorb(p, states, absorbing[0])
        if t:
            print(f"   Average steps until absorbed in {absorbing[0]}: " + ", ".join(f"from {k}: {v:.2f}" for k, v in t.items()))
    plot_components(traj, states, f"Markov chain of {seq}, start in {start_state}", plot_name)
    return p


def plot_components(traj, states, title, path):
    n = len(states)
    fig, axes = plt.subplots(1, n + 1, figsize=(3.2 * (n + 1), 3.4))
    xs = range(len(traj))
    for j, s in enumerate(states):
        ys = [v[j] for v in traj]
        axes[0].plot(xs, ys, marker="o", ms=3, color=COLORS[j % len(COLORS)], label=s)
        ax = axes[j + 1]
        ax.vlines(xs, 0, ys, color=COLORS[j % len(COLORS)], alpha=0.35)
        ax.plot(xs, ys, "o-", ms=3, lw=0.8, color=COLORS[j % len(COLORS)])
        ax.set_title(f"P({s}) after n steps", fontsize=9)
        ax.set_ylim(0, max(0.2, max(ys) * 1.15))
        ax.set_xlabel("step n")
        ax.grid(alpha=0.3)
    axes[0].set_title("All states", fontsize=9)
    axes[0].set_xlabel("step n")
    axes[0].set_ylabel("probability")
    axes[0].set_ylim(0, 1.05)
    axes[0].legend(fontsize=7)
    axes[0].grid(alpha=0.3)
    fig.suptitle(title, fontsize=10)
    plt.tight_layout()
    plt.savefig(path, dpi=130)


def main():
    ap = argparse.ArgumentParser(description="Transition probabilities, stochastic machines and Markov chains.")
    ap.add_argument("--seq", help="your own sequence (A, T, G, C, and extra symbols such as B)")
    ap.add_argument("--steps", type=int, default=10)
    ap.add_argument("--start", default="A")
    ap.add_argument("--random4", action="store_true", help="use a random 4-state machine instead of the board one")
    ap.add_argument("--no-show", action="store_true")
    a = ap.parse_args()

    if a.seq:
        analyse_sequence(a.seq.upper(), a.steps, a.start, "markov_seq.png")
    else:
        analyse_sequence(S1, a.steps, a.start, "markov_s1.png")
        print()
        analyse_sequence(S2, max(a.steps, 30), a.start, "markov_s2.png")

    print("\n" + "=" * 72)
    print("2-STATE MACHINES FROM THE BOARD")
    print("=" * 72)
    for name, m in BOARD2.items():
        _, sums, verdict = is_stochastic(m)
        print(f"  {name}: {m}  row sums {sums} -> {verdict}")

    print("\n" + "=" * 72)
    print("4-STATE MACHINE A, B, C, D" + (" (random)" if a.random4 else " (board)"))
    print("=" * 72)
    m4 = random_machine() if a.random4 else BOARD4
    st4 = "ABCD"
    print_matrix("   P", m4, st4, lambda v: f"{v:g}")
    outs = [st4[i] for i, r in enumerate(m4) if sum(1 for v in r if v > 0) == 3]
    print(f"   States with exactly 3 arrows out: {', '.join(outs) or 'none'}")
    print(f"   Verdict: {is_stochastic(m4)[2]}")
    traj = markov(m4, [1, 0, 0, 0], max(a.steps, 40))
    print("   n  " + "".join(f"{'P(' + s + ')':>9}" for s in st4))
    for k, v in enumerate(traj):
        if k <= 6 or k % 10 == 0:
            print(f"  {k:>2}  " + "".join(f"{x:>9.4f}" for x in v))
    plot_components(traj, st4, "4-state machine, start in A", "markov_4states.png")
    print("\nCharts saved as PNG files in this folder.")
    if not a.no_show:
        plt.show()


if __name__ == "__main__":
    main()
