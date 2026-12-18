"""17_figures.py -- Figures 2, 3, 4 and S2. Run from the project root after 06, 12, 15 and 16.
Needs numpy, scipy, pandas, matplotlib. Output: output/fig_twin.png, fig_worlds.png, fig_sources.png, fig_sources_het.png"""
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import gamma
O = "output/"; BLUE, RED, GREY = "#1F5FA8", "#C0501A", "#6B6B6B"
plt.rcParams.update({"font.size": 8, "axes.labelsize": 9, "axes.titlesize": 9, "axes.titlelocation": "left", "legend.fontsize": 8,
                     "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.spines.top": False, "axes.spines.right": False,
                     "legend.frameon": False, "savefig.dpi": 400, "savefig.bbox": "tight"})
def letters(axs, dx=-0.18):
    for a, l in zip(axs, "abcd"): a.text(dx, 1.04, l, transform=a.transAxes, fontsize=10, fontweight="bold")

def fig_twin():
    km = pd.read_csv(O + "twin_km.csv"); p = pd.read_csv(O + "twin_par.csv").set_index("par").val; fits = pd.read_csv(O + "demo64_frailty_fits.csv")
    fig, ax = plt.subplots(2, 2, figsize=(7, 5)); a, b, c, d = ax.ravel(); dash = (0, (3, 1.2))
    for z in (0, 1):
        for w, col, ls, lw, lab in (("AG", BLUE, "-", 2.6, "Frailty world"), ("AG0", RED, (0, (3, 2)), 1.4, "Degenerate twin")):
            q = km[(km.w == w) & (km.Z1 == z)]; a.plot(q.t, q.S, color=col, ls=ls, lw=lw, label=lab if z == 0 else None)
    a.text(1.75, .47, "$z_1=0$"); a.text(.12, .16, "$z_1=1$"); a.legend(loc="upper right")
    a.set(xlabel="Time", ylabel="Survival probability", xlim=(0, 5), ylim=(0, 1.02), title="Observed data: identical")
    t = np.linspace(.01, 5, 300); H0 = np.exp(p.b0) * t**p.k; base = p.k * t**(p.k - 1) * np.exp(p.b0)
    for i, g in enumerate(gamma.ppf((np.arange(40) + .5) / 40, 1 / p.v, scale=p.v)):
        b.plot(t, base * g, color=BLUE, lw=.5, alpha=.55, label="Frailty world: 40 individuals" if i == 0 else None)
    b.plot(t, base / (1 + p.v * H0), color=RED, lw=2.2, ls=dash, label="Twin: every individual"); b.legend(loc="upper left")
    b.set(xlabel="Time", ylabel="Individual hazard", xlim=(0, 5), ylim=(0, 5.6), title="Individual hazards at $z=0$: different")
    c.axhline(np.exp(p.b1), color=BLUE, lw=2.2); c.plot(t, np.exp(p.b1) * (1 + p.v * H0) / (1 + p.v * H0 * np.exp(p.b1)), color=RED, lw=2.2, ls=dash)
    c.text(4.9, 1.92, "Frailty world", color=BLUE, ha="right"); c.text(2.1, 1.46, "Twin (also the population\nhazard ratio in both worlds)", color=RED, va="bottom")
    c.set(xlabel="Time", ylabel="Individual hazard ratio of $z_1$", xlim=(0, 5), ylim=(1, 2.05), title="Individual hazard ratio: different")
    bins = np.arange(0, .56, .03)
    d.hist(fits[fits.world == "AG"].v, bins, color=BLUE, alpha=.35, label="Estimates, frailty world"); d.hist(fits[fits.world == "AG0"].v, bins, histtype="step", color=RED, lw=1.6, label="Estimates, twin")
    for x, col in ((p.v, BLUE), (0, RED)): d.plot([x], [46], marker="v", color=col, ms=8, ls="", clip_on=False); d.text(x + .018, 46, "True value", color=col, va="center")
    d.set(xlabel="Estimated frailty variance", ylabel="Samples (of 200)", xlim=(-.02, .56), ylim=(0, 70), title="Same estimates, different truth"); d.legend(loc="upper right")
    letters(ax.ravel()); fig.tight_layout(h_pad=1.6, w_pad=1.8); fig.savefig(O + "fig_twin.png"); plt.close(fig)

def fig_worlds():
    I, N = pd.read_csv(O + "worlds_individuals.csv"), pd.read_csv(O + "worlds_one.csv"); fig, ax = plt.subplots(2, 2, figsize=(7, 5))
    for j, (w, ttl) in enumerate((("A", "World A: every hazard rises"), ("B", "World B: every hazard rises, then falls"))):
        one = N[N.world == w]; a, c = ax[0, j], ax[1, j]
        for k, (_, q) in enumerate(I[I.world == w].groupby("id")): a.plot(q.t, q.h, color=BLUE, lw=.6, alpha=.55, label="40 individuals" if k == 0 else None)
        a.plot(one.t, one["pop"], color=RED, lw=2.4, label="Population hazard"); a.set(xlim=(0, 5), ylim=(0, 5.5), xlabel="Time", ylabel="Hazard", title=ttl)
        c.plot(one.t, one.truth, color=BLUE, lw=2.2, label="Own hazard"); c.plot(one.t, one["pop"], color=RED, lw=1.8, label="Oracle, no covariates")
        c.plot(one.t, one.Z, color=GREY, lw=1.6, ls=(0, (1, 1.2)), label="Oracle given $Z$"); c.plot(one.t, one.ZW, color="black", lw=1.6, ls=(0, (4, 1.6)), label="Oracle given $(Z,W)$")
        c.set(xlim=(0, 5), ylim=(0, 4.2), xlabel="Time", ylabel="Hazard", title=f"World {w}: one individual")
    ax[0, 1].legend(loc="upper right"); ax[1, 1].legend(loc="upper right"); letters(ax.ravel()); fig.tight_layout(h_pad=1.6, w_pad=1.8); fig.savefig(O + "fig_worlds.png"); plt.close(fig)

def fig_sources(knob, xlab, labs, fn, y1, y2, loc):
    raw, info = pd.read_csv(O + "demo_raw.csv"), pd.read_csv(O + "demo_info.csv"); xs = np.arange(6)
    m = raw[(raw.n == 500) & (raw.knob == knob)].assign(d=lambda x: x.dist * 1000).groupby(["world", "learner", "value"]).d.agg(["mean", "sem"])
    i = info[(info.knob == knob) & (info.world == "B")].sort_values("value"); fig, ax = plt.subplots(1, 3, figsize=(7.1, 2.55)); dash = (0, (4, 1.5))
    ax[0].plot(xs, i.missing * 1000, color="black", marker="o", mfc="white", lw=1.6, label="Missing information"); ax[0].plot(xs, m.loc[("B", "Cox")]["mean"], color=RED, marker="s", ms=4.5, ls=dash, lw=1.6, label="Excess error, Cox")
    ax[0].set(ylabel="Error (× 1000)", ylim=(0, y1), title="World B: source of error"); ax[0].legend(loc=loc)
    for x, w in ((ax[1], "A"), (ax[2], "B")):
        for k, col, mk, ls, lab in (("Cox", RED, "s", dash, "Cox"), ("AFT log-logistic", BLUE, "o", "-", "Log-logistic AFT")):
            z = m.loc[(w, k)]; x.errorbar(xs, z["mean"], 2 * z["sem"], color=col, marker=mk, ms=4.5, ls=ls, lw=1.6, elinewidth=1, label=lab)
        x.set(ylabel="Excess error (× 1000)", ylim=(0, y2), title=f"World {w}: excess error")
    ax[1].legend(loc="upper left")
    for x in ax: x.set_xticks(xs, labs); x.set_xlabel(xlab); x.set_xlim(-.3, 5.3)
    letters(ax, -.22); fig.tight_layout(w_pad=1.2); fig.savefig(O + fn); plt.close(fig)

fig_twin(); fig_worlds()
fig_sources("information", "Information in $W$ ($c$)", ["1/16", "1/4", "1", "4", "16", "64"], "fig_sources.png", 14, 8, "upper right")
fig_sources("heterogeneity", "Heterogeneity ($s$)", ["0.25", "0.5", "0.75", "1", "1.5", "2"], "fig_sources_het.png", 30, 11, "upper left")
