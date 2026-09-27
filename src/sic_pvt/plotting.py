"""Plotting utilities for Sprint-1 reduced-model outputs."""

from __future__ import annotations

import os
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/private/tmp/sic_pvt_matplotlib")
os.environ.setdefault("XDG_CACHE_HOME", "/private/tmp/sic_pvt_cache")

import matplotlib.pyplot as plt
import numpy as np


def save_pressure_history(recipes: dict, output: str | Path) -> None:
    fig, ax = plt.subplots()
    for name, recipe in recipes.items():
        ax.plot(recipe.t_min, recipe.pressure_torr, label=name)
    ax.set_xlabel("time (min)")
    ax.set_ylabel("Ar pressure (Torr)")
    ax.legend()
    fig.tight_layout()
    fig.savefig(output, dpi=180)
    plt.close(fig)


def save_flux_multiplier(recipes: dict, output: str | Path, reference_pressure_torr: float = 600.0) -> None:
    fig, ax = plt.subplots()
    for name, recipe in recipes.items():
        ax.plot(recipe.t_min, reference_pressure_torr / recipe.pressure_torr, label=name)
    ax.set_xlabel("time (min)")
    ax.set_ylabel("raw transport multiplier, P_ref/P")
    ax.legend()
    fig.tight_layout()
    fig.savefig(output, dpi=180)
    plt.close(fig)


def save_wafer_scatter_map(
    df,
    value_column: str,
    output: str | Path,
    *,
    title: str,
    cmap: str = "viridis",
    log_scale: bool = False,
    vmin: float | None = None,
    vmax: float | None = None,
) -> None:
    values = df[value_column].to_numpy()
    if log_scale:
        values = np.log10(np.clip(values, 1.0e-300, None))
        color_label = f"log10({value_column})"
    else:
        color_label = value_column

    fig, ax = plt.subplots(figsize=(6.2, 5.6))
    sc = ax.scatter(df["x_mm"], df["y_mm"], c=values, s=4.0, cmap=cmap, linewidths=0, vmin=vmin, vmax=vmax)
    radius = float(np.max(np.sqrt(df["x_mm"] ** 2 + df["y_mm"] ** 2)))
    wafer = plt.Circle((0.0, 0.0), radius, fill=False, color="black", linewidth=0.8)
    ax.add_patch(wafer)
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel("x (mm)")
    ax.set_ylabel("y (mm)")
    ax.set_title(title)
    ax.set_xlim(-radius * 1.03, radius * 1.03)
    ax.set_ylim(-radius * 1.03, radius * 1.03)
    cbar = fig.colorbar(sc, ax=ax, shrink=0.85)
    cbar.set_label(color_label)
    fig.tight_layout()
    fig.savefig(output, dpi=180)
    plt.close(fig)


def save_polytype_map(df, output: str | Path) -> None:
    codes = {"4H": 0, "6H": 1, "3C": 2}
    local = df.copy()
    local["polytype_code"] = local["dominant_polytype"].map(codes).fillna(-1)
    fig, ax = plt.subplots(figsize=(6.2, 5.6))
    sc = ax.scatter(local["x_mm"], local["y_mm"], c=local["polytype_code"], s=4.0, cmap="tab10", linewidths=0)
    radius = float(np.max(np.sqrt(local["x_mm"] ** 2 + local["y_mm"] ** 2)))
    ax.add_patch(plt.Circle((0.0, 0.0), radius, fill=False, color="black", linewidth=0.8))
    ax.set_aspect("equal", adjustable="box")
    ax.set_xlabel("x (mm)")
    ax.set_ylabel("y (mm)")
    ax.set_title("Dominant Reduced Nucleation Channel")
    cbar = fig.colorbar(sc, ax=ax, ticks=[0, 1, 2], shrink=0.85)
    cbar.ax.set_yticklabels(["4H", "6H", "3C"])
    fig.tight_layout()
    fig.savefig(output, dpi=180)
    plt.close(fig)


def save_recipe_metric_bars(summary_df, output: str | Path, metric: str, *, title: str, ylabel: str, log_scale: bool = False) -> None:
    fig, ax = plt.subplots(figsize=(8.5, 4.2))
    labels = summary_df["recipe"].to_list()
    values = summary_df[metric].to_numpy()
    ax.bar(range(len(labels)), values, color="#5b8c85")
    ax.set_xticks(range(len(labels)))
    ax.set_xticklabels(labels, rotation=35, ha="right")
    ax.set_ylabel(ylabel)
    ax.set_title(title)
    if log_scale:
        ax.set_yscale("log")
    fig.tight_layout()
    fig.savefig(output, dpi=180)
    plt.close(fig)


def save_sensitivity_boxplot(df, output: str | Path, metric: str, *, title: str, ylabel: str, log_scale: bool = True) -> None:
    recipes = list(dict.fromkeys(df["recipe"]))
    data = [df.loc[df["recipe"] == recipe, metric].to_numpy() for recipe in recipes]
    fig, ax = plt.subplots(figsize=(8.5, 4.2))
    ax.boxplot(data, labels=recipes, showfliers=False)
    ax.set_xticklabels(recipes, rotation=35, ha="right")
    ax.set_ylabel(ylabel)
    ax.set_title(title)
    if log_scale:
        ax.set_yscale("log")
    fig.tight_layout()
    fig.savefig(output, dpi=180)
    plt.close(fig)
