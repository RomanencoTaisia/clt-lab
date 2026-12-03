#!/usr/bin/env python3
"""CLT Lab — центральная предельная теорема у тебя в терминале.

Смотри, как сумма случайных величин превращается в колокол Гаусса,
и решай задачи на ЦПТ с автоматической проверкой симуляцией Монте-Карло.

Только стандартная библиотека Python 3.8+. Запуск: python clt_lab.py
"""
import argparse
import math
import os
import random
import sys
import time

# ---------- цвета ----------
if os.name == "nt":
    os.system("")  # включает ANSI-цвета в консоли Windows
USE_COLOR = sys.stdout.isatty() and not os.environ.get("NO_COLOR")


def c(text, code):
    return f"\033[{code}m{text}\033[0m" if USE_COLOR else text


BOLD, DIM, CYAN, MAG, YEL, GRN, RED = "1", "2", "36", "35", "33", "32", "31"


# ---------- распределения ----------
class Dist:
    def __init__(self, name, mean, var, sample, skew=None):
        self.name, self.mean, self.var, self.sample, self.skew = name, mean, var, sample, skew

    @property
    def sd(self):
        return math.sqrt(self.var)


def poisson_sample(lam):
    # алгоритм Кнута, для больших λ — нормальное приближение
    if lam > 50:
        return max(0, round(random.gauss(lam, math.sqrt(lam))))
    limit, k, p = math.exp(-lam), 0, 1.0
    while True:
        p *= random.random()
        if p <= limit:
            return k
        k += 1


def parse_dist(spec):
    """Строка вида 'uniform:9,11' → объект Dist."""
    kind, _, args = spec.partition(":")
    kind = kind.strip().lower()
    nums = [float(x) for x in args.split(",")] if args and kind != "disc" else []

    if kind in ("uniform", "u"):
        a, b = nums
        return Dist(f"U[{a:g}; {b:g}]", (a + b) / 2, (b - a) ** 2 / 12, lambda: random.uniform(a, b), 0.0)
    if kind in ("exp", "e"):
        m = nums[0]
        return Dist(f"Exp(среднее {m:g})", m, m * m, lambda: random.expovariate(1 / m), 2.0)
    if kind in ("bern", "b"):
        p = nums[0]
        return Dist(f"Bernoulli({p:g})", p, p * (1 - p), lambda: 1 if random.random() < p else 0,
                    (1 - 2 * p) / math.sqrt(p * (1 - p)))
    if kind in ("pois", "p"):
        lam = nums[0]
        return Dist(f"Pois({lam:g})", lam, lam, lambda: poisson_sample(lam), 1 / math.sqrt(lam))
    if kind in ("dice", "d"):
        return Dist("Кубик 1..6", 3.5, 35 / 12, lambda: random.randint(1, 6), 0.0)
    if kind == "disc":
        vals, probs = [], []
        for part in args.split(","):
            v, p = part.split("=")
            vals.append(float(v))
            probs.append(float(p))
        if abs(sum(probs) - 1) > 1e-9:
            raise ValueError(f"вероятности дают в сумме {sum(probs)}, а не 1")
        m = sum(v * p for v, p in zip(vals, probs))
        var = sum((v - m) ** 2 * p for v, p in zip(vals, probs))
        skew = sum((v - m) ** 3 * p for v, p in zip(vals, probs)) / var ** 1.5 if var else 0
        label = ", ".join(f"{v:g} (p={p:g})" for v, p in zip(vals, probs))
        return Dist(f"дискретное: {label}", m, var, lambda: random.choices(vals, probs)[0], skew)
    raise ValueError(f"не знаю распределение '{kind}'")


PRESETS = {
    "1": ("Кубик", "dice"),
    "2": ("Экспонента (сильно скошена)", "exp:30"),
    "3": ("Бернулли p=0.1 (очень несимметрично)", "bern:0.1"),
    "4": ("Пуассон λ=2", "pois:2"),
    "5": ("Карточная игра из ДЗ: +15 / -100 / 0", "disc:15=0.8,-100=0.1,0=0.1"),
    "6": ("Равномерное [9; 11] — детали Lego", "uniform:9,11"),
}


# ---------- математика ----------
def phi(z):
    """Функция стандартного нормального распределения Φ(z)."""
    return 0.5 * (1 + math.erf(z / math.sqrt(2)))


def normal_pdf(z):
    return math.exp(-z * z / 2) / math.sqrt(2 * math.pi)


def std_sums(dist, n, count):
    mu, s = n * dist.mean, dist.sd * math.sqrt(n)
    return [(sum(dist.sample() for _ in range(n)) - mu) / s for _ in range(count)]


# ---------- рисование ----------
BLOCKS = " ▁▂▃▄▅▆▇█"
LO, HI = -4.0, 4.0


def histogram(zs, bins, height):
    counts = [0] * bins
    width = (HI - LO) / bins
    for z in zs:
        if LO <= z < HI:
            counts[int((z - LO) / width)] += 1
    total = len(zs) * width
    dens = [k / total for k in counts]
    curve = [normal_pdf(LO + (i + 0.5) * width) for i in range(bins)]
    top = max(max(dens), max(curve)) * 1.05
    rows = []
    for r in range(height, 0, -1):
        line = []
        for d, g in zip(dens, curve):
            level = d / top * height - (r - 1)
            curve_here = r - 1 <= g / top * height < r
            if level >= 1:
                ch = c("█", CYAN)
            elif level > 0:
                ch = c(BLOCKS[max(1, int(level * 8))], CYAN)
            else:
                ch = " "
            if curve_here:
                ch = c("●", MAG) if level <= 0 else c("◆", YEL)
            line.append(ch)
        rows.append("│" + "".join(line))
    axis = "└" + "─" * bins
    labels = " " + "".join(
        f"{int(LO + i * (HI - LO) / 8):<{bins // 8}d}" for i in range(8)
    )
    return rows + [axis, c(labels, DIM)]


def max_gap(zs):
    """Расстояние Колмогорова: насколько эмпирика далека от Φ."""
    zs = sorted(zs)
    m = len(zs)
    return max(max(abs((i + 1) / m - phi(z)), abs(i / m - phi(z))) for i, z in enumerate(zs))


def bar(value, good=0.02, width=24):
    filled = min(width, int(value / 0.25 * width))
    color = GRN if value < good else YEL if value < 0.08 else RED
    return c("▮" * filled, color) + c("▯" * (width - filled), DIM)


# ---------- режимы ----------
def show(dist, max_n, samples, delay, bins=64, height=16):
    clear = "\033[2J\033[H" if USE_COLOR else "\n" * 3
    print(clear, end="")
    for n in list(range(1, min(max_n, 10) + 1)) + list(range(12, max_n + 1, 3)):
        zs = std_sums(dist, n, samples)
        gap = max_gap(zs)
        skew = dist.skew / math.sqrt(n) if dist.skew is not None else None
        out = [
            c("  CLT LAB", BOLD + ";" + MAG) + c("  ·  центральная предельная теорема вживую", DIM),
            "",
            f"  Распределение: {c(dist.name, BOLD)}",
            f"  Суммируем n = {c(f'{n:>3}', BOLD + ';' + YEL)} величин, {samples} повторов, "
            f"нормируем: (Sₙ − nμ) / (σ√n)",
            "",
            *("  " + row for row in histogram(zs, bins, height)),
            "",
            f"  {c('█', CYAN)} гистограмма сумм   {c('●', MAG)} колокол N(0,1)   {c('◆', YEL)} совпали",
            f"  Отличие от нормального (Колмогоров): {bar(gap)} {gap:.3f}",
        ]
        if skew is not None:
            out.append(f"  Асимметрия суммы γ/√n:              {bar(abs(skew) / 4)} {skew:+.3f}")
        print(("\033[H" if USE_COLOR else "") + "\n".join(o + "\033[K" for o in out), flush=True)
        time.sleep(delay)
    print("\n  " + c("Вот и вся магия: какой бы кривой ни была исходная величина,", GRN))
    print("  " + c("сумма многих независимых копий ведёт себя как нормальная.", GRN) + "\n")


def solve(dist, n, lt=None, gt=None, between=None, cc=False, sims=20000):
    mu, sd = n * dist.mean, dist.sd * math.sqrt(n)
    h = 0.5 if cc else 0.0
    print(c("\n  CLT LAB · решатель", BOLD + ";" + MAG))
    print(f"  X ~ {dist.name}")
    print(f"  E X = {dist.mean:.6g},   Var X = {dist.var:.6g}")
    print(f"  S = X₁ + … + X{n}:  E S = n·EX = {mu:.6g},  Var S = n·VarX = {n * dist.var:.6g},"
          f"  σ_S = {sd:.6g}")
    if lt is not None:
        z = (lt - h - mu) / sd
        p, desc, test = phi(z), f"P(S < {lt:g})", lambda s: s < lt
        steps = f"Φ(({lt:g}{' − 0.5' if cc else ''} − {mu:.6g}) / {sd:.6g}) = Φ({z:.4f})"
    elif gt is not None:
        z = (gt + h - mu) / sd
        p, desc, test = 1 - phi(z), f"P(S > {gt:g})", lambda s: s > gt
        steps = f"1 − Φ(({gt:g}{' + 0.5' if cc else ''} − {mu:.6g}) / {sd:.6g}) = 1 − Φ({z:.4f})"
    else:
        a, b = between
        za, zb = (a - h - mu) / sd, (b + h - mu) / sd
        p, desc, test = phi(zb) - phi(za), f"P({a:g} ≤ S ≤ {b:g})", lambda s: a <= s <= b
        steps = f"Φ({zb:.4f}) − Φ({za:.4f})"
    print(f"\n  {desc} ≈ {steps}")
    print(f"  {c('Ответ по ЦПТ:', BOLD)} {c(f'{p:.4f}', BOLD + ';' + YEL)}")

    print(c(f"\n  Проверяю честной симуляцией ({sims} экспериментов)…", DIM), end="", flush=True)
    hits = sum(test(sum(dist.sample() for _ in range(n))) for _ in range(sims))
    mc = hits / sims
    err = 1.96 * math.sqrt(max(mc * (1 - mc), 1e-12) / sims)
    print("\r\033[K" if USE_COLOR else "\n", end="")
    print(f"  {c('Монте-Карло:', BOLD)} {mc:.4f} ± {err:.4f}")
    diff = abs(p - mc)
    if diff <= err + 0.005:
        print("  " + c("✓ ЦПТ и симуляция сходятся — приближение отличное.", GRN))
    elif diff < 0.03:
        print("  " + c("≈ Близко, но не идеально: попробуй --cc (поправка на непрерывность)"
                       " или n побольше.", YEL))
    else:
        print("  " + c("✗ ЦПТ тут врёт заметно: n мало или распределение слишком скошено.", RED))
    print()


def menu():
    print(c("\n  CLT LAB", BOLD + ";" + MAG) + c(" · выбери распределение\n", DIM))
    for k, (title, spec) in PRESETS.items():
        print(f"   {c(k, YEL)}  {title:<42} {c(spec, DIM)}")
    print(f"   {c('7', YEL)}  Своё (например uniform:0,1 или disc:1=0.5,10=0.5)")
    choice = input("\n  Номер: ").strip()
    spec = input("  Спецификация: ").strip() if choice == "7" else PRESETS.get(choice, PRESETS["2"])[1]
    max_n = input("  До какого n растить сумму? [50]: ").strip()
    show(parse_dist(spec), int(max_n or 50), 4000, 0.25)


def main():
    ap = argparse.ArgumentParser(
        description="CLT Lab: центральная предельная теорема в терминале",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""примеры:
  python clt_lab.py                                    интерактивное меню
  python clt_lab.py show exp:30 -n 60                  анимация для экспоненты
  python clt_lab.py solve disc:15=0.8,-100=0.1,0=0.1 -n 40 --lt 0
  python clt_lab.py solve pois:2 -n 80 --gt 139 --cc
  python clt_lab.py solve bern:0.657 -n 130 --between 70 90

распределения: uniform:a,b  exp:mean  bern:p  pois:lambda  dice  disc:v1=p1,v2=p2,...""")
    sub = ap.add_subparsers(dest="cmd")
    s = sub.add_parser("show", help="анимация: сумма превращается в колокол")
    s.add_argument("dist")
    s.add_argument("-n", type=int, default=50, help="максимальное число слагаемых")
    s.add_argument("--samples", type=int, default=4000)
    s.add_argument("--delay", type=float, default=0.25)
    r = sub.add_parser("solve", help="P(S...) по ЦПТ + проверка Монте-Карло")
    r.add_argument("dist")
    r.add_argument("-n", type=int, required=True)
    g = r.add_mutually_exclusive_group(required=True)
    g.add_argument("--lt", type=float, help="P(S < x)")
    g.add_argument("--gt", type=float, help="P(S > x)")
    g.add_argument("--between", type=float, nargs=2, metavar=("A", "B"), help="P(A ≤ S ≤ B)")
    r.add_argument("--cc", action="store_true", help="поправка на непрерывность (для целых S)")
    r.add_argument("--sims", type=int, default=20000)
    a = ap.parse_args()

    try:
        if a.cmd == "show":
            show(parse_dist(a.dist), a.n, a.samples, a.delay)
        elif a.cmd == "solve":
            solve(parse_dist(a.dist), a.n, a.lt, a.gt, a.between, a.cc, a.sims)
        else:
            menu()
    except (ValueError, IndexError) as e:
        sys.exit(f"Ошибка: {e}. Смотри примеры: python clt_lab.py -h")
    except KeyboardInterrupt:
        print("\033[0m\n")


if __name__ == "__main__":
    main()
