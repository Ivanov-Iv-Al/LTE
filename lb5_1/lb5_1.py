import os
import numpy as np
import matplotlib.pyplot as plt

os.makedirs("images", exist_ok=True)

plt.rcParams.update({
    "font.family": "serif",
    "font.size": 12,
    "axes.titlesize": 13,
    "axes.labelsize": 12
})


def generate_zadoff_chu(u: int, N: int, q: int = 0) -> np.ndarray:
    n = np.arange(N)
    cf = N % 2
    return np.exp(-1j * np.pi * u * n * (n + cf + 2 * q) / N)


fig, ax = plt.subplots(figsize=(8, 2.2), dpi=300)
ax.axis("off")
formula_text = (
    r"$x_u(n) = \exp\left(-j \frac{\pi u n (n + c_f + 2q)}{N_{ZC}}\right), \quad 0 \leq n < N_{ZC}$"
    "\n\n"
    r"$c_f = N_{ZC}\ \mathrm{mod}\ 2, \quad \mathrm{gcd}(N_{ZC}, u) = 1$"
)
ax.text(0.5, 0.5, formula_text, fontsize=15, ha="center", va="center",
        bbox=dict(boxstyle="round,pad=0.6", facecolor="#f8f9fa", edgecolor="#cccccc"))
plt.tight_layout()
plt.savefig("images/zc_formula.png", dpi=300, bbox_inches="tight")
plt.close()

N_ZC = 63
u = 25
zc_seq = generate_zadoff_chu(u=u, N=N_ZC)

fig, ax = plt.subplots(figsize=(6, 6), dpi=300)

theta = np.linspace(0, 2 * np.pi, 400)
ax.plot(np.cos(theta), np.sin(theta), linestyle="--", color="gray", alpha=0.6,
        label=r"Единичная окружность $|x_u(n)| = 1$")

sample_idx = 3
ax.annotate(
    "", xy=(zc_seq[sample_idx].real, zc_seq[sample_idx].imag), xytext=(0, 0),
    arrowprops=dict(arrowstyle="->", color="crimson", lw=1.8)
)
ax.text(zc_seq[sample_idx].real * 0.45, zc_seq[sample_idx].imag * 0.45 + 0.08,
        r"$|x_u(n)| = 1$", color="crimson", fontsize=11)

ax.scatter(zc_seq.real, zc_seq.imag, color="#1f77b4", s=45, zorder=3,
           label=f"Отсчеты ZC ($N_{{ZC}}={N_ZC}, u={u}$)")

ax.axhline(0, color="black", linewidth=0.8, alpha=0.5)
ax.axvline(0, color="black", linewidth=0.8, alpha=0.5)
ax.set_xlim(-1.3, 1.3)
ax.set_ylim(-1.3, 1.3)
ax.set_aspect("equal", adjustable="box")
ax.grid(True, linestyle=":", alpha=0.6)
ax.set_xlabel(r"Действительная часть $\mathrm{Re}\{x_u(n)\}$")
ax.set_ylabel(r"Мнимая часть $\mathrm{Im}\{x_u(n)\}$")
ax.set_title("Сигнальное созвездие последовательности Zadoff-Chu")
ax.legend(loc="upper right", fontsize=10)

plt.tight_layout()
plt.savefig("images/zc_const_amp.png", dpi=300, bbox_inches="tight")
plt.close()

lags = np.arange(N_ZC)
tau_shift = 20
zc_shifted = np.roll(zc_seq, tau_shift)
cross_corr = np.array([
    np.abs(np.sum(zc_shifted * np.conj(np.roll(zc_seq, tau)))) / N_ZC
    for tau in lags
])

fig, ax = plt.subplots(figsize=(8.5, 4.2), dpi=300)
markerline, stemlines, baseline = ax.stem(lags, cross_corr, linefmt="#1f77b4", markerfmt="o", basefmt="k-")
plt.setp(markerline, markersize=5)
plt.setp(stemlines, linewidth=1.3)

ax.annotate(
    f"Пик корреляции при лаге $\\tau = {tau_shift}$\n(амплитуда = 1.0)",
    xy=(tau_shift, 1.0), xytext=(tau_shift + 8, 0.82),
    arrowprops=dict(arrowstyle="->", color="crimson", lw=1.5),
    fontsize=11, color="crimson", fontweight="bold"
)

ax.set_xlim(-1, N_ZC)
ax.set_ylim(-0.05, 1.15)
ax.grid(True, linestyle=":", alpha=0.6)
ax.set_xlabel(r"Величина циклического сдвига (лаг $\tau$), отсчеты")
ax.set_ylabel(r"Нормированный модуль АКФ $|R(\tau)|$")
ax.set_title(f"Периодическая автокорреляционная функция Zadoff-Chu ($N_{{ZC}}={N_ZC}, u={u}$)")

plt.tight_layout()
plt.savefig("images/zc_autocorr.png", dpi=300, bbox_inches="tight")
plt.close()

print("Все изображения успешно сохранены в папку images/!")
