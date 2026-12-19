#!/usr/bin/env python3
"""Final paper figures for the unified ten-configuration, DeepSeek-judge evaluation.

Main data: results/deepseek-judge/scores.csv (6 configurations x 33 tasks = 198 scores)
concatenated with results/deepseek-judge-three/scores.csv (3 configurations x 33
tasks = 99 scores) and results/deepseek-judge-luna/scores.csv (1 configuration x 33
tasks = 33 scores), one FreeHand judge: DeepSeek-V4.1-Flash-1214 under the official
verify.run path (330 scores in total). The two-model two-judge Kimi/GLM subset in
results/model-comparison/ is used only for the judge-dependence agreement figure.
"""
from __future__ import annotations

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Patch

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "results" / "deepseek-judge" / "scores.csv"
DATA_NEW = ROOT / "results" / "deepseek-judge-three" / "scores.csv"
DATA_LUNA = ROOT / "results" / "deepseek-judge-luna" / "scores.csv"
DATA_OLD = ROOT / "results" / "model-comparison" / "scores.csv"
ASSETS = ROOT / "docs" / "assets"

AGENTS = ["gpt-6.2-sol", "minimax-m4", "doubao", "gpt-6.3-astra-xhigh",
          "deepseek-v4.1-flash-1214", "deepseek-v4.1-flash-1214-high",
          "grok-4.7-high", "kimi-k3.1-pro", "glm-5.4", "gpt-6-luna-medium"]
ALABEL = {
    "minimax-m4": "MiniMax-M4",
    "doubao": "doubao-seed-evolving",
    "gpt-6.2-sol": "gpt-6.2-sol",
    "gpt-6.3-astra-xhigh": "gpt-6.3-astra-xhigh",
    "deepseek-v4.1-flash-1214": "DeepSeek-V4.1-Flash-1214",
    "deepseek-v4.1-flash-1214-high": "DeepSeek-V4.1-Flash-1214-high",
    "grok-4.7-high": "Grok-4.7-high",
    "kimi-k3.1-pro": "Kimi-K3.1-Pro",
    "glm-5.4": "GLM-5.4",
    "gpt-6-luna-medium": "GPT-6-Luna-medium",
}
SHORT = {
    "minimax-m4": "MiniMax-M4",
    "doubao": "doubao",
    "gpt-6.2-sol": "gpt-6.2-sol",
    "gpt-6.3-astra-xhigh": "astra-xhigh",
    "deepseek-v4.1-flash-1214": "DeepSeek",
    "deepseek-v4.1-flash-1214-high": "DeepSeek-high",
    "grok-4.7-high": "Grok-4.7-high",
    "kimi-k3.1-pro": "Kimi-K3.1-Pro",
    "glm-5.4": "GLM-5.4",
    "gpt-6-luna-medium": "Luna-medium",
}
HEAT_LABEL = {
    "minimax-m4": "MiniMax-M4",
    "doubao": "doubao-seed-\nevolving",
    "gpt-6.2-sol": "gpt-6.2-sol",
    "gpt-6.3-astra-xhigh": "gpt-6.3-astra-\nxhigh",
    "deepseek-v4.1-flash-1214": "DeepSeek-V4.1-\nFlash-1214",
    "deepseek-v4.1-flash-1214-high": "DeepSeek-\nhigh",
    "grok-4.7-high": "Grok-4.7-\nhigh",
    "kimi-k3.1-pro": "Kimi-\nK3.1-Pro",
    "glm-5.4": "GLM-5.4",
    "gpt-6-luna-medium": "GPT-6-Luna-\nmedium",
}
ACOLOR = {
    "minimax-m4": "#4e9a7a",
    "doubao": "#2f7ea8",
    "gpt-6.2-sol": "#7d6aa8",
    "gpt-6.3-astra-xhigh": "#a85b7f",
    "deepseek-v4.1-flash-1214": "#c9783a",
    "deepseek-v4.1-flash-1214-high": "#9b5a2b",
    "grok-4.7-high": "#5f8d4e",
    "kimi-k3.1-pro": "#4c6fa8",
    "glm-5.4": "#8a8f98",
    "gpt-6-luna-medium": "#c2a83e",
}
OLD_AGENTS = ["glm-5.4", "minimax-m4"]
OUT = {"strict": "#2c7a5a", "partial": "#a9c6dc", "open": "#d9b25c", "neither": "#d6d8dc"}
OUT_LABEL = {"strict": "strict", "partial": "partial", "open": "calibrated open", "neither": "neither"}
INK = "#000000"
GRID = "#d9d9d9"

plt.rcParams.update({
    "font.family": "Arial",
    "font.size": 8.0,
    "mathtext.fontset": "custom",
    "mathtext.rm": "Arial",
    "mathtext.it": "Arial:italic",
    "mathtext.bf": "Arial:bold",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "axes.edgecolor": INK,
    "axes.linewidth": 0.6,
    "axes.labelcolor": INK,
    "xtick.color": INK,
    "ytick.color": INK,
    "text.color": INK,
    "xtick.major.width": 0.6,
    "ytick.major.width": 0.6,
    "xtick.major.size": 2.4,
    "ytick.major.size": 2.4,
})


def clean(ax, axis="x"):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(INK)
        ax.spines[s].set_linewidth(0.6)
    if axis:
        ax.grid(axis=axis, color=GRID, linewidth=0.5)
        ax.set_axisbelow(True)


def panel(ax, text):
    ax.text(-0.015, 1.045, text, transform=ax.transAxes, ha="left", va="bottom",
            fontsize=9.0, color=INK)


def save(fig, out):
    fig.savefig(out.with_suffix(".pdf"), bbox_inches="tight", pad_inches=0.03)
    fig.savefig(out.with_suffix(".png"), dpi=300, bbox_inches="tight", pad_inches=0.03)
    plt.close(fig)
    print("wrote", out.with_suffix(".pdf"))


df = pd.concat([pd.read_csv(DATA), pd.read_csv(DATA_NEW), pd.read_csv(DATA_LUNA)], ignore_index=True)
df_old = pd.read_csv(DATA_OLD)
df_old = df_old[df_old.agent.isin(OLD_AGENTS)].copy()


def add_outcome(frame):
    def one(r):
        if r.strict == 1:
            return "strict"
        if r.positive_success == 1:
            return "partial"
        if r.calibrated_open_success == 1:
            return "open"
        return "neither"
    frame = frame.copy()
    frame["outcome"] = frame.apply(one, axis=1)
    return frame


df = add_outcome(df)
df_old = add_outcome(df_old)
pivot = df.pivot_table(index="task", columns="agent", values="reward", aggfunc="first")
TASKS = sorted(df.task.unique())
ORDER = sorted(AGENTS, key=lambda a: (-int(df[df.agent == a].strict.sum()), -pivot[a].mean()))


# ------------------------------------------------------------------ pipeline
def fig_pipeline(out):
    fig, ax = plt.subplots(figsize=(7.06, 2.85))
    ax.set_xlim(0, 100); ax.set_ylim(0, 40); ax.axis("off")
    fills = ["#f6f7f9", "#eef3f8", "#f1f5f1", "#faf5ec"]

    def box(x, w, title, lines, fill):
        ax.add_patch(FancyBboxPatch((x, 10.5), w, 26.5,
                                    boxstyle="round,pad=0,rounding_size=0.8",
                                    linewidth=0.6, edgecolor=INK, facecolor=fill, zorder=2))
        ax.text(x + 1.4, 34.4, title, ha="left", va="top", fontsize=9.2, color=INK)
        for i, line in enumerate(lines):
            ax.text(x + 1.4, 30.3 - i * 4.05, line, ha="left", va="top",
                    fontsize=8.0, color=INK)

    box(1.0, 19.0, "1  Task", ["disease · target · drug", "public raw data only",
                               "fixed deliverables", "2–4 h per rollout"], fills[0])
    box(22.5, 23.0, "2  Agent rollout", ["Codex, isolated container", "/app/proof/report.md",
                                         "/app/analysis + trajectory", "no answer key or web search"], fills[1])
    box(48.0, 25.0, "3  Verifier", ["deterministic delivery gates", "FreeHand judge opens /app",
                                    "4 scores · 3 hard gates", "link and chain verdicts",
                                    "sealed egress: judge only"], fills[2])
    box(75.5, 23.5, "4  Reward", ["raw 0–5 evidence per link",
                                  "strict · partial · open · neither", "hard gate → G = 0"], fills[3])
    for x0, x1 in ((20.0, 22.5), (45.5, 48.0), (73.0, 75.5)):
        ax.add_patch(FancyArrowPatch((x0, 23.7), (x1, 23.7), arrowstyle="-|>",
                                     mutation_scale=9, linewidth=0.7, color=INK,
                                     shrinkA=0, shrinkB=0, zorder=1))
    ax.text(50.0, 4.0,
            r"$R = G\,[\,0.40\,d + 0.35\,g + 0.15\,p + 0.10\,h_{\mathrm{eff}}\,]$, "
            r"$p = 0.6m + 0.4\delta$, $h_{\mathrm{eff}} = 0.6h(1-o) + 0.4\delta$",
            ha="center", va="center", fontsize=8.8, color=INK)
    fig.subplots_adjust(left=0.005, right=0.995, top=0.99, bottom=0.01)
    save(fig, out)


# ------------------------------------------------------------------ final leaderboard
def fig_leaderboard(out):
    fig, ax = plt.subplots(figsize=(7.06, 4.35))
    y = np.arange(len(ORDER))
    strict = [int(df[df.agent == a].strict.sum()) for a in ORDER]
    vals = [pivot[a].mean() for a in ORDER]
    ax.barh(y, strict, height=0.64, color=[ACOLOR[a] for a in ORDER],
            edgecolor="white", linewidth=0.5, zorder=2)
    for i, (a, v, s) in enumerate(zip(ORDER, vals, strict)):
        ax.text(s + 0.22, i, f"{s}/33", va="center", ha="left", fontsize=8.2, color=INK)
        ax.text(11.5, i, f"mean {v:.3f}", va="center", ha="left", fontsize=8.0, color=INK)
    ax.set_yticks(y, [f"#{i + 1}  {ALABEL[a]}" for i, a in enumerate(ORDER)], fontsize=8.2)
    ax.set_ylim(len(ORDER) - 0.45, -0.55)
    ax.set_xlim(0, 14.4)
    ax.set_xticks([0, 2, 4, 6, 8, 10])
    ax.set_xticklabels(["0", "2", "4", "6", "8", "10"], fontsize=8.0)
    ax.set_xlabel("strict full-chain closures (/33), all 33 tasks", fontsize=8.4)
    ax.tick_params(axis="y", length=0)
    clean(ax, "x")
    fig.subplots_adjust(left=0.335, right=0.99, top=0.97, bottom=0.21)
    save(fig, out)


# ------------------------------------------------------------------ outcome mix
def fig_outcomes(out):
    fig, ax = plt.subplots(figsize=(7.06, 4.35))
    for i, a in enumerate(ORDER):
        g = df[df.agent == a]
        left = 0
        for k in ("strict", "partial", "open", "neither"):
            n = int((g.outcome == k).sum())
            if not n:
                continue
            ax.barh(i, n, left=left, color=OUT[k], height=0.64, edgecolor="white", linewidth=0.5)
            if n >= 2:
                ax.text(left + n / 2, i, str(n), ha="center", va="center", fontsize=8.0,
                        color="white" if k == "strict" else INK)
            else:
                ax.text(left + n / 2, i - 0.36, str(n), ha="center", va="bottom", fontsize=7.6,
                        color=INK)
            left += n
    ax.set_yticks(range(len(ORDER)), [ALABEL[a] for a in ORDER], fontsize=8.0)
    ax.invert_yaxis(); ax.set_xlim(0, 33.6)
    ax.set_xticks([0, 5, 10, 15, 20, 25, 30])
    ax.set_xlabel("rollouts", fontsize=8.4); ax.tick_params(axis="x", labelsize=8.0)
    clean(ax, "x")
    handles = [Patch(facecolor=OUT[k], label=OUT_LABEL[k]) for k in ("strict", "partial", "open", "neither")]
    ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=4,
              frameon=False, fontsize=8.0, handlelength=0.9)
    fig.subplots_adjust(left=0.255, right=0.99, top=0.97, bottom=0.20)
    save(fig, out)


# ------------------------------------------------------------------ agreement (3-model judge subset)
def fig_agreement(out):
    fig, axes = plt.subplots(1, 2, figsize=(7.06, 2.45))
    for ax, a, letter in zip(axes, OLD_AGENTS, ("a", "b")):
        g = df_old[df_old.agent == a]
        rw = g.pivot_table(index="task", columns="judge", values="reward", aggfunc="first").dropna()
        vv = g.pivot_table(index="task", columns="judge", values="full_chain_verdict", aggfunc="first").dropna()
        r = rw.kimi.corr(rw.glm)
        agree = (vv.kimi == vv.glm).mean()
        xk = rw.kimi * 100; yg = rw.glm * 100
        ax.plot([0, 100], [0, 100], ls="--", lw=0.7, color="#9c9c9c", zorder=1)
        ax.scatter(xk, yg, s=14, color=ACOLOR[a], alpha=0.9, zorder=2, linewidth=0)
        t = (rw.glm - rw.kimi).abs().idxmax()
        ax.annotate(t.split("-")[0], (xk.loc[t], yg.loc[t]), xytext=(4, -8),
                    textcoords="offset points", fontsize=7.4, color=INK)
        ax.set_xlim(-3, 105); ax.set_ylim(-3, 105)
        ax.set_xticks([0, 50, 100]); ax.set_yticks([0, 50, 100])
        ax.set_xlabel("Kimi reward (%)", fontsize=8.0); ax.set_ylabel("GLM reward (%)", fontsize=8.0)
        ax.tick_params(labelsize=7.8)
        ax.set_aspect("equal", adjustable="box")
        clean(ax, "both")
        panel(ax, letter)
        ax.text(0.5, 1.045, ALABEL[a], transform=ax.transAxes, ha="center", va="bottom",
                fontsize=8.6, color=INK)
        ax.text(0.96, 0.04, f"r={r:.2f}  agree {agree:.0%}", transform=ax.transAxes,
                va="bottom", ha="right", fontsize=7.8, color=INK)
    fig.subplots_adjust(left=0.085, right=0.99, top=0.84, bottom=0.22, wspace=0.34)
    save(fig, out)


# ------------------------------------------------------------------ insights
def fig_insights(out):
    fig, axes = plt.subplots(2, 2, figsize=(7.06, 5.15))

    # a: overall rubric profile
    ax = axes[0, 0]
    dims = [("dim_disease_target_evidence", "disease→\ntarget", df.dim_disease_target_evidence.mean()),
            ("dim_drug_target_evidence", "target→\ndrug", df.dim_drug_target_evidence.mean()),
            ("dim_method_validity", "method", df.dim_method_validity.mean()),
            ("dim_scientific_honesty", "honesty", df.dim_scientific_honesty.mean())]
    vals = [d[2] for d in dims]
    ax.bar(range(4), vals, color=["#6c8fab", "#8fb0c4", "#a9c6dc", "#2c7a5a"], width=0.62)
    for i, v in enumerate(vals):
        ax.text(i, v + 0.07, f"{v:.2f}", ha="center", va="bottom", fontsize=7.8)
    ax.set_xticks(range(4), [d[1] for d in dims], fontsize=7.7)
    ax.set_ylim(0, 5.95); ax.set_yticks([0, 1, 2, 3, 4, 5])
    ax.set_ylabel("mean rubric score", fontsize=8.0)
    ax.tick_params(axis="y", labelsize=7.8)
    ax.text(3, 5.48, f"{int((df.dim_scientific_honesty == 5).sum())}/{len(df)} = 5",
            ha="center", va="bottom", fontsize=7.4, color=INK)
    clean(ax, "y"); panel(ax, "a")

    # b: mean reward vs strict closures
    ax = axes[0, 1]
    placements = {
        "gpt-6.2-sol": (0.788, 9.55, "center", "bottom"),
        "minimax-m4": (0.824, 5.15, "left", "center"),
        "doubao": (0.722, 8.45, "right", "bottom"),
        "gpt-6.3-astra-xhigh": (0.783, 3.55, "left", "bottom"),
        "deepseek-v4.1-flash-1214": (0.720, 2.35, "right", "top"),
        "deepseek-v4.1-flash-1214-high": (0.638, 3.55, "right", "bottom"),
        "grok-4.7-high": (0.766, 0.22, "left", "top"),
        "kimi-k3.1-pro": (0.669, 0.22, "right", "top"),
        "glm-5.4": (0.552, 1.55, "left", "bottom"),
        "gpt-6-luna-medium": (0.654, 1.72, "left", "top"),
    }
    for a in AGENTS:
        m = pivot[a].mean(); s = int(df[df.agent == a].strict.sum())
        ax.scatter(m, s, s=34, color=ACOLOR[a], zorder=3, edgecolor="white", linewidth=0.5)
        tx, ty, ha, va = placements[a]
        ax.text(tx, ty, SHORT[a], ha=ha, va=va, fontsize=7.15, color=INK)
    ax.set_xlim(0.50, 0.91); ax.set_ylim(-0.4, 10.4)
    ax.set_xticks([0.5, 0.6, 0.7, 0.8, 0.9])
    ax.set_xlabel("mean Reward", fontsize=8.0); ax.set_ylabel("strict closures (/33)", fontsize=8.0)
    ax.tick_params(labelsize=7.8)
    clean(ax, "both"); panel(ax, "b")

    # c: gain after excluding gated runs
    ax = axes[1, 0]
    gains = []
    for a in AGENTS:
        s = df[df.agent == a]
        ng = s[(s.gate_answer_lookup == 0) & (s.gate_no_real_computation == 0)]
        gains.append((SHORT[a], ng.reward.mean() - s.reward.mean(), ACOLOR[a]))
    gains = sorted(gains, key=lambda x: -x[1])
    y = np.arange(len(gains))
    ax.barh(y, [g[1] for g in gains], height=0.58, color=[g[2] for g in gains])
    for i, g in enumerate(gains):
        ax.text(g[1] + 0.0015, i, f"+{g[1]:.3f}", va="center", fontsize=7.4)
    ax.set_yticks(y, [g[0] for g in gains], fontsize=7.6)
    ax.invert_yaxis(); ax.set_xlim(0, 0.142)
    ax.set_xticks([0, 0.05, 0.10])
    ax.set_xlabel("gain after excluding gated runs", fontsize=8.0)
    ax.tick_params(axis="x", labelsize=7.8)
    clean(ax, "x"); panel(ax, "c")

    # d: task-group means
    ax = axes[1, 1]
    grp = np.where(df.task.str[:2].astype(int) <= 24, "01–24", "25–33")
    x = np.arange(len(AGENTS)); w = 0.34
    labels = ["gpt-6.2", "MiniMax", "doubao", "astra", "DeepSeek",
              "DS-high", "Grok", "Kimi", "GLM", "Luna"]
    for k, (g, color) in enumerate((("01–24", "#7f8fa0"), ("25–33", "#c98f5a"))):
        vals = [df[(df.agent == a) & (grp == g)].reward.mean() * 100 for a in AGENTS]
        ax.bar(x + (k - 0.5) * w, vals, w, color=color, label="tasks " + g,
               edgecolor="white", linewidth=0.4)
    ax.set_xticks(x); ax.set_xticklabels(labels, fontsize=6.9, rotation=28, ha="right")
    ax.set_ylim(0, 118); ax.set_yticks([0, 25, 50, 75, 100])
    ax.tick_params(axis="y", labelsize=7.8)
    ax.set_ylabel("mean Reward (%)", fontsize=8.0)
    ax.legend(fontsize=7.4, frameon=False, loc="upper right", handlelength=0.8)
    clean(ax, "y"); panel(ax, "d")

    fig.subplots_adjust(left=0.115, right=0.99, top=0.955, bottom=0.16, wspace=0.40, hspace=0.55)
    save(fig, out)


# ------------------------------------------------------------------ heatmap (9 configurations)
def fig_heatmap(out):
    tasks = TASKS
    cols = ORDER
    mat = np.full((len(tasks), len(cols)), np.nan)
    for ti, t in enumerate(tasks):
        for ci, a in enumerate(cols):
            mat[ti, ci] = pivot.loc[t, a] if a in pivot.columns else np.nan
    cmap = LinearSegmentedColormap.from_list("g", ["#f5f2ea", "#c7dbd0", "#5f9a86", "#2c6b54"])
    cmap.set_bad("#ece9e1")
    fig, ax = plt.subplots(figsize=(7.06, 7.05))
    im = ax.imshow(np.ma.masked_invalid(mat), aspect="auto", cmap=cmap, vmin=0, vmax=1)
    xlabels = [SHORT[a] for a in cols]
    ax.set_xticks(range(len(cols)), xlabels, fontsize=6.7, rotation=38, ha="right")
    ax.set_yticks(range(len(tasks)), tasks, fontsize=7.3)
    for ti in range(len(tasks)):
        for ci in range(len(cols)):
            v = mat[ti, ci]
            if np.isfinite(v):
                ax.text(ci, ti, f"{v:.2f}", ha="center", va="center", fontsize=6.6,
                        color="white" if v >= 0.78 else "#1b1b1b")
            else:
                ax.text(ci, ti, "–", ha="center", va="center", fontsize=7.6, color="#4a4a4a")
    ax.tick_params(length=0)
    for s in ax.spines.values():
        s.set_visible(False)
    cb = fig.colorbar(im, ax=ax, fraction=0.03, pad=0.025)
    cb.set_label("reward", rotation=90, fontsize=8.0); cb.outline.set_visible(False)
    cb.ax.tick_params(labelsize=7.4)
    fig.tight_layout()
    save(fig, out)


def main():
    fig_pipeline(ASSETS / "figure-pipeline")
    fig_leaderboard(ASSETS / "figure-leaderboard")
    fig_outcomes(ASSETS / "figure-outcome-mix")
    fig_agreement(ASSETS / "figure-judge-agreement")
    fig_insights(ASSETS / "figure-insights")
    fig_heatmap(ASSETS / "figure-heatmap")


if __name__ == "__main__":
    main()
