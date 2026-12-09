import os
import numpy as np
import matplotlib.pyplot as plt

os.makedirs("images", exist_ok=True)

plt.rcParams.update({
    "font.family": "serif",
    "font.size": 11,
    "axes.titlesize": 12,
    "axes.labelsize": 11
})


def generate_pss_lte(q: int) -> np.ndarray:

    n1 = np.arange(0, 31)
    n2 = np.arange(31, 62)
    d1 = np.exp(-1j * np.pi * q * n1 * (n1 + 1) / 63.0)
    d2 = np.exp(-1j * np.pi * q * (n2 + 1) * (n2 + 2) / 63.0)
    return np.concatenate([d1, d2])


def generate_zc_prach(q: int, N_zc: int = 839) -> np.ndarray:

    n = np.arange(N_zc)
    return np.exp(-1j * np.pi * q * n * (n + 1) / N_zc)


def get_prach_preamble(q: int, nu: int, N_cs: int = 26, N_zc: int = 839) -> np.ndarray:

    x_q = generate_zc_prach(q, N_zc)
    C_v = (nu * N_cs) % N_zc if N_cs != 0 else 0
    return np.roll(x_q, -C_v)


fig, ax = plt.subplots(figsize=(8.8, 3.0), dpi=300)
ax.axis("off")
formula_text = (
    r"$\mathrm{PSS\ (62\ символа):}\quad d_q(n) = \exp\left(-j\frac{\pi q n(n+1)}{63}\right)\ [n=0\dots 30], \quad "
    r"\exp\left(-j\frac{\pi q (n+1)(n+2)}{63}\right)\ [n=31\dots 61]$"
    "\n\n"
    r"$\mathrm{PRACH\ (N_{ZC}=839):}\quad x_q(n) = \exp\left(-j\frac{\pi q n(n+1)}{N_{ZC}}\right), \quad "
    r"x_{q,\nu}(n) = x_q((n + \nu N_{CS})\ \mathrm{mod}\ N_{ZC})$"
)
ax.text(0.5, 0.5, formula_text, fontsize=12, ha="center", va="center",
        bbox=dict(boxstyle="round,pad=0.6", facecolor="#f8f9fa", edgecolor="#cccccc"))
plt.tight_layout()
plt.savefig("images/zc_formula.png", dpi=300, bbox_inches="tight")
plt.close()

pss_25 = generate_pss_lte(25)
pss_29 = generate_pss_lte(29)
pss_34 = generate_pss_lte(34)

fig = plt.figure(figsize=(10.5, 4.5), dpi=300)

ax1 = fig.add_subplot(1, 2, 1, projection="polar")
ax1.scatter(np.angle(pss_25), np.abs(pss_25), marker="x", s=45, color="#1f77b4", label="q = 25")
ax1.scatter(np.angle(pss_29), np.abs(pss_29), marker="o", s=35, facecolors="none", edgecolors="crimson", label="q = 29")
ax1.scatter(np.angle(pss_34), np.abs(pss_34), marker="s", s=35, facecolors="none", edgecolors="#2ca02c", label="q = 34")
ax1.set_ylim(0, 1.2)
ax1.set_rticks([0.2, 0.4, 0.6, 0.8, 1.0])
ax1.set_title("а) Созвездие PSS (q = 25, 29, 34)", pad=14)
ax1.legend(loc="lower left", bbox_to_anchor=(-0.15, -0.15), fontsize=9)

ax2 = fig.add_subplot(1, 2, 2)
lags_pss = np.arange(-61, 62)
ccf_pss = np.correlate(pss_25, pss_29, mode="full") / 62.0
ax2.plot(lags_pss, np.abs(ccf_pss), color="#1f77b4", linewidth=1.2)
ax2.set_xlim(-62, 62)
ax2.set_ylim(0, 1.0)
ax2.grid(True, linestyle=":", alpha=0.6)
ax2.set_xlabel("Сдвиг n, отсчеты")
ax2.set_ylabel("Модуль ВКФ |R(n)|")
ax2.set_title("б) Взаимная корреляция PSS (q1 = 25, q2 = 29)")

plt.tight_layout()
plt.savefig("images/zc_pss_analysis.png", dpi=300, bbox_inches="tight")
plt.close()

prach_q120 = generate_zc_prach(q=120, N_zc=839)
prach_q719 = generate_zc_prach(q=719, N_zc=839)

fig = plt.figure(figsize=(5.5, 5.2), dpi=300)
ax = fig.add_subplot(1, 1, 1, projection="polar")
ax.scatter(np.angle(prach_q120), np.abs(prach_q120), s=10, color="crimson", alpha=0.8)
ax.set_ylim(0, 1.15)
ax.set_rticks([0.2, 0.4, 0.6, 0.8, 1.0])
ax.set_title("ZC-последовательность преамбулы PRACH\n(Формат 0, N_ZC = 839, q = 120)", pad=15)

plt.tight_layout()
plt.savefig("images/zc_prach_const.png", dpi=300, bbox_inches="tight")
plt.close()

fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(8.8, 6.2), dpi=300)

preamble_0 = get_prach_preamble(q=120, nu=0, N_cs=26, N_zc=839)
preamble_3 = get_prach_preamble(q=120, nu=3, N_cs=26, N_zc=839)
lags_prach = np.arange(839)
acf_prach = np.array([
    np.abs(np.sum(preamble_3 * np.conj(np.roll(preamble_0, -tau)))) / 839.0
    for tau in lags_prach
])

ax1.plot(lags_prach, acf_prach, color="#1f77b4", linewidth=1.1)
ax1.annotate(
    "Пик на сдвиге C_3 = 3 * 26 = 78\n(|R| = 1.000)",
    xy=(78, 1.0), xytext=(160, 0.78),
    arrowprops=dict(arrowstyle="->", color="crimson", lw=1.4),
    fontsize=10, color="crimson", fontweight="bold"
)
ax1.set_xlim(0, 838)
ax1.set_ylim(-0.05, 1.15)
ax1.grid(True, linestyle=":", alpha=0.6)
ax1.set_xlabel("Величина циклического сдвига, отсчеты")
ax1.set_ylabel("|R(n)|")
ax1.set_title("а) Циклическая автокорреляция преамбулы [3] (q = 120, N_CS = 26)")

lags_ccf = np.arange(-838, 839)
ccf_prach = np.correlate(prach_q120, prach_q719, mode="full") / 839.0
ax2.plot(lags_ccf, np.abs(ccf_prach), color="#1f77b4", linewidth=0.9)
ax2.axhline(1.0 / np.sqrt(839.0), color="crimson", linestyle="--", linewidth=1.2,
            label=f"Теоретический уровень 1/sqrt(839) = {1.0/np.sqrt(839.0):.4f}")
ax2.set_xlim(-839, 839)
ax2.set_ylim(0, 0.25)
ax2.grid(True, linestyle=":", alpha=0.6)
ax2.set_xlabel("Сдвиг n, отсчеты")
ax2.set_ylabel("|R(n)|")
ax2.set_title("б) Взаимнокорреляционная функция преамбул при q = 120 и q = 719")
ax2.legend(loc="upper right", fontsize=9)

plt.tight_layout()
plt.savefig("images/zc_prach_corr.png", dpi=300, bbox_inches="tight")
plt.close()
