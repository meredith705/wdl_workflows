#!/usr/bin/env python3
"""Plot the columns: sex, diagnosis, age_onset, age_dx, age_enrollment,
age_death, pmi, cohort, ancestry, diagnosis_category.

Usage:
    python plot_metadata.py metadata.csv            # saves plots to ./plots
    python plot_metadata.py metadata.tsv -o figs    # custom output dir
"""
import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd

CATEGORICAL = ["sex", "diagnosis", "cohort", "ancestry", "diagnosis_category", "race_CARD", "dx_at_draw"]
NUMERIC = ["age_onset", "age_dx", "age_enrollment", "age_death", "pmi", "age_blood"]
LABELS = {"pmi": "PMI (post-mortem interval, hours)"}

# Okabe-Ito colorblind-safe palette, assigned in fixed order
PALETTE = ["#0072B2", "#E69F00", "#009E73", "#CC79A7",
           "#56B4E9", "#D55E00", "#F0E442", "#999999"]
# Separate set of colors for diagnosis (distinct from the ancestry palette)
DIAGNOSIS_PALETTE = ["#332288", "#88CCEE", "#44AA99", "#117733",
                     "#999933", "#DDCC77", "#CC6677", "#882255", "#AA4499"]  # Tol muted
MAX_CATS = 15  # show top N categories, fold the rest into "Other"


def load(path):
    sep = "\t" if str(path).lower().endswith((".tsv", ".txt")) else ","
    df = pd.read_csv(path, sep=sep)
    df.columns = [c.strip() for c in df.columns]
    for c in NUMERIC:
        if c in df:
            df[c] = pd.to_numeric(df[c], errors="coerce")
    return df


def style(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.grid(axis="y", alpha=0.25)
    ax.set_axisbelow(True)


def plot_categorical(df, col, out):
    counts = df[col].fillna("Missing").astype(str).value_counts()
    if len(counts) > MAX_CATS:
        top = counts.iloc[:MAX_CATS]
        counts = pd.concat([top, pd.Series({"Other": counts.iloc[MAX_CATS:].sum()})])
    fig, ax = plt.subplots(figsize=(max(5, 0.5 * len(counts) + 2), 4))
    bars = ax.bar(counts.index, counts.values, color=PALETTE[0], width=0.7)
    ax.bar_label(bars, padding=2, fontsize=8)
    ax.set_title(f"{col} (n={counts.sum()})")
    ax.set_ylabel("Count")
    plt.setp(ax.get_xticklabels(), rotation=45, ha="right")
    style(ax)
    fig.tight_layout()
    fig.savefig(out / f"{col}_counts.png", dpi=200)
    plt.close(fig)


def folded_counts(df, col):
    counts = df[col].fillna("Missing").astype(str).value_counts()
    if len(counts) > MAX_CATS:
        top = counts.iloc[:MAX_CATS]
        counts = pd.concat([top, pd.Series({"Other": counts.iloc[MAX_CATS:].sum()})])
    return counts


def color_map(df, col, palette):
    """Fixed color per category (sorted so colors stay stable across plots/runs)."""
    cmap = plt.get_cmap("tab20")
    codes = sorted(folded_counts(df, col).index)
    return {c: (palette[i] if i < len(palette) else cmap(i % 20))
            for i, c in enumerate(codes)}


AGE_LABELS = {"age_death": "Age at death", "age_blood": "Age at blood draw"}


def plot_age_by_diagnosis(df, out, age_col, dx_col):
    """Horizontal box plot of age_col, one row per dx_col value, colored by dx_col."""
    if age_col not in df or dx_col not in df:
        return
    sub = df[[age_col, dx_col]].dropna()
    if sub.empty:
        print(f"skip {age_col} by {dx_col}: no data")
        return
    color_of = color_map(df, dx_col, DIAGNOSIS_PALETTE)
    top = folded_counts(df, dx_col).index
    order = [d for d in sub[dx_col].astype(str).value_counts().index
             if d in top][:MAX_CATS]
    order = order[::-1]  # most common at top
    data = [sub.loc[sub[dx_col].astype(str) == d, age_col] for d in order]
    fig, ax = plt.subplots(figsize=(7, max(3, 0.5 * len(order) + 1.5)))
    kw = dict(patch_artist=True, showfliers=False, medianprops=dict(color="#222", lw=1.5))
    try:
        bp = ax.boxplot(data, orientation="horizontal", **kw)  # matplotlib >= 3.10
    except TypeError:
        bp = ax.boxplot(data, vert=False, **kw)
    for patch, d in zip(bp["boxes"], order):
        patch.set(facecolor=color_of.get(d, "#999999"), alpha=0.85)
    ax.set_yticklabels([f"{d} (n={len(v)})" for d, v in zip(order, data)])
    label = AGE_LABELS.get(age_col, age_col)
    ax.set_xlabel(f"{label} (years)")
    ax.set_title(f"{label} by {dx_col}")
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.grid(axis="x", alpha=0.25)
    ax.set_axisbelow(True)
    fig.tight_layout()
    fig.savefig(out / f"{age_col}_by_{dx_col}.png", dpi=200)
    plt.close(fig)


def plot_all_age_by_diagnosis(df, out):
    """Every available age column (age_death, age_blood) x diagnosis column
    (diagnosis, dx_at_draw) combination."""
    for age_col in ("age_death", "age_blood"):
        for dx_col in ("diagnosis", "dx_at_draw"):
            plot_age_by_diagnosis(df, out, age_col, dx_col)


def plot_stacked(df, out, col, stack_col, palette):
    """Bar chart of `col` counts, stacked by `stack_col`, colors match the hbar plot."""
    d = df[[col, stack_col]].copy()
    d[col] = d[col].fillna("Missing").astype(str)
    d[stack_col] = d[stack_col].fillna("Missing").astype(str)
    color_of = color_map(df, stack_col, palette)
    top = [c for c in folded_counts(df, stack_col).index if c != "Other"]
    d[stack_col] = d[stack_col].where(d[stack_col].isin(top), "Other")
    tab = pd.crosstab(d[col], d[stack_col])
    tab = tab.loc[tab.sum(axis=1).sort_values(ascending=False).index]
    stack_order = sorted(tab.columns)
    fig, ax = plt.subplots(figsize=(max(5, 1.2 * len(tab) + 2), 4.5))
    bottom = pd.Series(0, index=tab.index)
    for s in stack_order:
        ax.bar(tab.index, tab[s], bottom=bottom, label=s, width=0.7,
               color=color_of.get(s, "#999999"), edgecolor="white", linewidth=1)
        bottom = bottom + tab[s]
    for i, total in enumerate(bottom):
        ax.text(i, total, str(int(total)), ha="center", va="bottom", fontsize=8)
    ax.set_title(f"{col} by {stack_col} (n={int(bottom.sum())})")
    ax.set_ylabel("Count")
    ax.legend(title=stack_col, frameon=False, bbox_to_anchor=(1.01, 1), loc="upper left")
    style(ax)
    fig.tight_layout()
    fig.savefig(out / f"{col}_by_{stack_col}_stacked.png", dpi=200)
    plt.close(fig)


def plot_hbar(df, out, col, palette):
    """Horizontal bar chart, one color per category."""
    counts = folded_counts(df, col).iloc[::-1]  # largest at top
    color_of = color_map(df, col, palette)
    fig, ax = plt.subplots(figsize=(6, max(3, 0.45 * len(counts) + 1.5)))
    bars = ax.barh(counts.index, counts.values,
                   color=[color_of[c] for c in counts.index], height=0.7)
    ax.bar_label(bars, padding=3, fontsize=8)
    ax.set_title(f"{col} (n={counts.sum()})")
    ax.set_xlabel("Count")
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.grid(axis="x", alpha=0.25)
    ax.set_axisbelow(True)
    fig.tight_layout()
    fig.savefig(out / f"{col}_counts.png", dpi=200)
    plt.close(fig)


def plot_numeric(df, col, out):
    data = df[col].dropna()
    if data.empty:
        print(f"skip {col}: no numeric data")
        return
    fig, ax = plt.subplots(figsize=(5.5, 4))
    ax.hist(data, bins=30, color=PALETTE[0], edgecolor="white")
    ax.axvline(data.median(), color="#444", ls="--", lw=1)
    ax.set_title(f"{LABELS.get(col, col)}  (n={len(data)}, median={data.median():.1f})")
    ax.set_xlabel(LABELS.get(col, col))
    ax.set_ylabel("Count")
    style(ax)
    fig.tight_layout()
    fig.savefig(out / f"{col}_hist.png", dpi=200)
    plt.close(fig)


def plot_numeric_by_group(df, num, group, out):
    """Box plot of a numeric column split by a categorical column."""
    sub = df[[num, group]].dropna()
    if sub.empty:
        return
    keep = sub[group].value_counts().index[:8]
    sub = sub[sub[group].isin(keep)]
    order = list(keep)
    fig, ax = plt.subplots(figsize=(max(5, 0.9 * len(order) + 2), 4))
    groups = [sub.loc[sub[group] == g, num] for g in order]
    bp = ax.boxplot(groups, patch_artist=True, showfliers=False)
    ax.set_xticklabels(order)
    for patch in bp["boxes"]:
        patch.set(facecolor=PALETTE[0], alpha=0.6)
    ax.set_title(f"{num} by {group}")
    ax.set_ylabel(num)
    plt.setp(ax.get_xticklabels(), rotation=45, ha="right")
    style(ax)
    fig.tight_layout()
    fig.savefig(out / f"{num}_by_{group}.png", dpi=200)
    plt.close(fig)


def plot_age_overview(df, out):
    """All age columns side by side, to compare onset -> dx -> enrollment -> death."""
    cols = [c for c in ["age_onset", "age_dx", "age_enrollment", "age_death"] if c in df]
    data = [df[c].dropna() for c in cols]
    if not any(len(d) for d in data):
        return
    fig, ax = plt.subplots(figsize=(6, 4))
    bp = ax.boxplot(data, patch_artist=True, showfliers=True)
    ax.set_xticklabels(cols)
    for patch, color in zip(bp["boxes"], PALETTE):
        patch.set(facecolor=color, alpha=0.6)
    ax.set_ylabel("Age (years)")
    ax.set_title("Age variables")
    style(ax)
    fig.tight_layout()
    fig.savefig(out / "age_overview.png", dpi=200)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("file", help="CSV/TSV with the metadata columns")
    ap.add_argument("-o", "--out", default="plots")
    args = ap.parse_args()

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    df = load(args.file)

    missing = [c for c in CATEGORICAL + NUMERIC if c not in df]
    if missing:
        print("Warning, columns not found:", missing)

    for c in CATEGORICAL:
        if c in df:
            if c == "ancestry":
                plot_hbar(df, out, "ancestry", PALETTE)
            elif c == "sex" and "ancestry" in df:
                plot_stacked(df, out, "sex", "ancestry", PALETTE)
            elif c == "diagnosis":
                plot_hbar(df, out, "diagnosis", DIAGNOSIS_PALETTE)
            else:
                plot_categorical(df, c, out)
    for c in NUMERIC:
        if c in df:
            plot_numeric(df, c, out)
    plot_age_overview(df, out)
    plot_all_age_by_diagnosis(df, out)
    if "ancestry" in df and "diagnosis" in df:
        plot_stacked(df, out, "ancestry", "diagnosis", DIAGNOSIS_PALETTE)
    for g in ("diagnosis_category", "sex"):
        if g in df:
            for n in NUMERIC:
                if n in df:
                    plot_numeric_by_group(df, n, g, out)

    print(f"Saved plots to {out.resolve()}")


if __name__ == "__main__":
    main()