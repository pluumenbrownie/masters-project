import csv
from functools import cache
from typing import Any
import matplotlib.pyplot as plt
import matplotlib as mpl
from matplotlib.ticker import FuncFormatter
from matplotlib.patches import Rectangle
import numpy as np
import typer
from time import asctime
import json
import os
import re
import random as rd
from scipy.stats import linregress  # type: ignore
from itertools import cycle, chain
from lmfit import models  # type: ignore

# https://lmfit.github.io/lmfit-py/model.html?highlight=result#lmfit.model.ModelResult
# https://lmfit.github.io/lmfit-py/model.html?highlight=result#lmfit.model.Model

from plot_data import (
    par_temp_pools,
    par_temp_log_e,
    log_e_hill_climbing,
    log_e_annealing,
)

plt.rcParams["figure.constrained_layout.use"] = True
FIGSIZE = (8, 5)
FIGSIZE_LARGER = (10, 10)
plt.rcParams["figure.figsize"] = FIGSIZE

EXPORT_FORMAT = "pdf"
PERCENTILE_SETTINGS = [25, 50, 75]

app = typer.Typer()


def find_floats(text: str) -> list[float]:
    pattern = r"[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?"
    return [float(match) for match in re.findall(pattern, text)]


def sort_datapoints(sorted_data):
    return sorted(sorted_data, key=lambda x: find_floats(x[0])[0])  # type: ignore


@app.command()
def prove_annealing_time_dependence(save: bool = False):
    prove_time_dependence(save, "./results/simulated_annealing", "Annealing")


def prove_time_dependence(
    save: bool, folder: str, name: str, dataset: str = ""
) -> None:
    time_seconds = []
    iccs_covered = []

    for filename in filter(lambda name: name[-4:] == "json", os.listdir(folder)):
        with open(folder + "/" + filename, "r") as file:
            content = json.load(file)
        if dataset and dataset not in filename:
            continue
        time_seconds.append(float(content["time_seconds"]))
        iccs_covered.append(int(content["iccs_checked"]))

    x_range = [min(iccs_covered) * 0.995, max(iccs_covered) * 1.005]
    fit = linregress(iccs_covered, time_seconds)
    print(fit)
    fitline = lambda x: fit.slope * x + fit.intercept

    plt.plot(iccs_covered, time_seconds, "o", label="datapoints")
    plt.plot(x_range, list(map(fitline, x_range)), "--", label="linear fit")

    plt.xlabel("ICCs calculated")
    plt.ylabel("time (s)")
    plt.title(f"{name} time dependence")
    plt.legend()
    plt.xlim(*x_range)
    name = "".join(["_" if l == " " else l for l in name])
    if save:
        plt.savefig(
            f"./results/plots/{name}_time_dependence_{asctime()}.{EXPORT_FORMAT}"
        )
    plt.show()


@app.command()
def plot_sa(save: bool = False) -> None:
    folder = "./results/simulated_annealing"
    temp_plotted = False
    fig, ax = plt.subplots(1, 1)
    ax2 = ax.twinx()

    for filename in filter(lambda name: name[-4:] == ".csv", os.listdir(folder)):
        with open(folder + "/" + filename, "r") as file:
            content = csv.reader(file.readlines())
        log_e = []
        temperature = []

        next(content)
        for line in content:
            log_e.append(float(line[0]))
            temperature.append(float(line[1]))

        ax.plot(range(len(log_e)), log_e, "-", color="#1f77b4", alpha=0.3)
        if not temp_plotted:
            ax2.semilogy(range(len(temperature)), temperature, "r-", label="T")
            temp_plotted = True

    ax.set_xlabel("step")
    ax.set_ylabel("log(E)")
    ax2.set_ylabel("log(T)")
    fig.suptitle("Log(E) of Simulated Annealing")
    plt.legend()
    ax.set_xlim(-50, len(log_e))
    if save:
        plt.savefig(f"./results/plots/simulated_annealing_{asctime()}.{EXPORT_FORMAT}")
    plt.show()


@app.command()
def prove_parallel_time_dependence(save: bool = False) -> None:
    prove_time_dependence(
        save, "./results/parallel_tempering_timing", "Parallel tempering"
    )


class AnnealingDeclutter:
    def __init__(self, keys: list[str], values: list[str], names: list[str]) -> None:
        self.keys = keys
        self.values = values
        self.names = names
        self.first_plot = dict.fromkeys(self.keys, True)

    def __call__(self, name: str) -> str:
        for key, value, curve_name in zip(self.keys, self.values, self.names):
            if key in name:
                if self.first_plot[key]:
                    plt.plot(
                        [],
                        [],
                        value,
                        color="#00000000",
                        ms=9,
                        mec="k",
                        lw=2,
                        label=curve_name,
                    )
                    self.first_plot[key] = False
                return value
        raise ValueError

    def declutter(self, name: str) -> str:
        tag = name[4:]
        if "exp" in name:
            return str(self.exp(tag))
        elif "lin" in name:
            return tag
        elif "log" in name:
            if "_" not in tag:
                return "1e6 - " + str(float(tag))
            else:
                return tag[-1] + "e5 - " + str(float(tag[:2]))
        elif "sig" in name:
            return str(int(tag) * 1000)
        return name

    def sortable(self, name) -> tuple[str, float]:
        tag = name[4:]
        if "exp" in name:
            decay = self.exp(tag)
            return (name[0:3], -decay)
        elif "lin" in name:
            return (name[0:3], -float(tag))
        elif "log" in name:
            if "s" in name:
                return (name[0:3], -float(tag[:2]))
            return (name[0:3], 1 - float(tag[:2]))
        elif "sig" in name:
            return (name[0:3], float(tag))
        return (name, 0.0)

    def exp(self, tag) -> float:
        decay = find_floats(tag)[0] * 0.001
        if tag[0:2] == "00":
            decay /= 100.0
        elif tag[0] == "0":
            decay /= 10.0
        return decay

    def reset(self):
        self.first_plot = dict.fromkeys(self.keys, True)


@app.command()
def sa_shapes(save: bool = False) -> None:
    folder = "./results/simulated_annealing_shapes"
    data: dict[str, dict[str, list[float | int]]] = {}

    best: None | tuple[str, float] = None
    for filename in filter(lambda name: name[-4:] == "json", os.listdir(folder)):
        with open(folder + "/" + filename, "r") as file:
            content = json.load(file)
        name = filename[7:-14]
        best_log_e = float(content["log_e"])
        data.setdefault(name, {}).setdefault("log_e", []).append(best_log_e)
        data.setdefault(name, {}).setdefault("iccs", []).append(
            int(content["iccs_checked"])
        )
        if not best or best_log_e > best[1]:
            best = (filename[7:-5], best_log_e)

    print(f"best: {best[0]} with {best[1]}")  # type: ignore

    shapes = AnnealingDeclutter(
        ["sig", "exp", "lin", "cus", "log"],
        ["*", "^", "s", "x", "o"],
        ["sigmoid", "exponential", "linear", "custom", "geometric"],
    )
    sorted_data = [x for x in data.items()]
    sorted_data = sorted(sorted_data, key=lambda x: shapes.sortable(x[0]))
    colors = cycle(plt.cm.tab10.colors)  # type: ignore

    for (name, points), color in zip(sorted_data, colors):
        log_e = np.array(points["log_e"])
        iccs = np.array(points["iccs"])
        plt.plot(
            iccs,
            log_e,
            shapes(name),
            label=str(shapes.declutter(name)),
            color=color,
            alpha=0.75,
        )

        log_e_percentiles = np.percentile(log_e, PERCENTILE_SETTINGS)
        iccs_percentiles = np.percentile(iccs, PERCENTILE_SETTINGS)
        plt.errorbar(
            iccs_percentiles[1],
            log_e_percentiles[1],
            xerr=[
                [iccs_percentiles[1] - iccs_percentiles[0]],
                [iccs_percentiles[2] - iccs_percentiles[1]],
            ],
            yerr=[
                [log_e_percentiles[1] - log_e_percentiles[0]],
                [log_e_percentiles[2] - log_e_percentiles[1]],
            ],
            fmt=shapes(name),
            color=color,
            ms=9,
            mec="k",
            capsize=4,
            lw=2,
        )

    plt.legend(ncol=4)
    plt.xlabel("ICCs calculated")
    plt.ylabel("log(E)")
    plt.title("Annealing shapes comparison")
    add_runtime_axis("simulated_annealing")
    if save:
        plt.savefig(f"./results/plots/annealing_shapes_{asctime()}.{EXPORT_FORMAT}")
    plt.show()
    shapes.reset()

    medians = []
    median_iccs = []
    for (name, points), color in zip(sorted_data, colors):
        if "lin" in name or "exp_10" in name:
            continue
        log_e = np.array(points["log_e"])
        iccs = np.array(points["iccs"])
        plt.plot(
            iccs,
            log_e,
            shapes(name),
            label=shapes.declutter(name),
            color=color,
            alpha=0.75,
        )

        log_e_percentiles = np.percentile(log_e, PERCENTILE_SETTINGS)
        iccs_percentiles = np.percentile(iccs, PERCENTILE_SETTINGS)
        medians.append(log_e_percentiles[1])
        median_iccs.append(iccs_percentiles[1])
        plt.errorbar(
            iccs_percentiles[1],
            log_e_percentiles[1],
            xerr=[
                [iccs_percentiles[1] - iccs_percentiles[0]],
                [iccs_percentiles[2] - iccs_percentiles[1]],
            ],
            yerr=[
                [log_e_percentiles[1] - log_e_percentiles[0]],
                [log_e_percentiles[2] - log_e_percentiles[1]],
            ],
            fmt=shapes(name),
            color=color,
            ms=9,
            mec="k",
            capsize=4,
            lw=2,
        )
    # fit_inverse_linear(medians, median_iccs)

    plt.legend(ncol=2)
    plt.xlabel("ICCs calculated")
    plt.ylabel("log(E)")
    plt.title("Annealing shapes best curves")
    xlims = plt.xlim()
    plt.hlines([-2400000], xlims[0], xlims[1], colors="#000000", linestyles="dashed")
    plt.xlim(xlims)
    add_runtime_axis("simulated_annealing")
    if save:
        plt.savefig(
            f"./results/plots/annealing_shapes_best_curves_{asctime()}.{EXPORT_FORMAT}"
        )
    plt.show()


@app.command()
def sa_exp_decay(save: bool = False) -> None:
    folder = "./results/simulated_annealing_longer"
    data: dict[float, dict[str, list[float | int]]] = {}

    best: None | tuple[str, float] = None
    for filename in filter(lambda name: name[-4:] == "json", os.listdir(folder)):
        with open(folder + "/" + filename, "r") as file:
            content = json.load(file)
        decay = find_floats(filename)[1]
        best_log_e = float(content["log_e"])
        data.setdefault(decay, {}).setdefault("log_e", []).append(best_log_e)
        data.setdefault(decay, {}).setdefault("iccs", []).append(
            int(content["iccs_checked"])
        )
        if not best or best_log_e > best[1]:
            best = (filename[7:-5], best_log_e)

    print(f"best: {best[0]} with {best[1]}")  # type: ignore

    sorted_data = [x for x in data.items()]
    sorted_data = sorted(sorted_data, key=lambda x: x[0])
    colors = plt.cm.tab10.colors  # type: ignore

    for (name, points), color in zip(sorted_data, colors):
        log_e = np.array(points["log_e"])
        iccs = np.array(points["iccs"])
        plt.plot(iccs, log_e, "o", label=str(name), color=color, alpha=0.75)

        log_e_percentiles = np.percentile(log_e, PERCENTILE_SETTINGS)
        iccs_percentiles = np.percentile(iccs, PERCENTILE_SETTINGS)
        plt.errorbar(
            iccs_percentiles[1],
            log_e_percentiles[1],
            xerr=[
                [iccs_percentiles[1] - iccs_percentiles[0]],
                [iccs_percentiles[2] - iccs_percentiles[1]],
            ],
            yerr=[
                [log_e_percentiles[1] - log_e_percentiles[0]],
                [log_e_percentiles[2] - log_e_percentiles[1]],
            ],
            fmt="o",
            color=color,
            ms=9,
            mec="k",
            capsize=4,
            lw=2,
        )

    plt.legend()
    plt.xlabel("ICCs calculated")
    plt.ylabel("log(E)")
    plt.title("Exponential decay speed")
    add_runtime_axis("simulated_annealing")
    if save:
        plt.savefig(f"./results/plots/annealing_exp_decay_{asctime()}.{EXPORT_FORMAT}")
    plt.show()


@app.command()
def plot_heating(save: bool = False) -> None:
    folder = "./results/heating_test_3"
    temp_plotted = False
    fig, ax = plt.subplots(1, 1)
    ax2 = ax.twinx()

    for filename in filter(lambda name: name[-4:] == ".csv", os.listdir(folder)):
        with open(folder + "/" + filename, "r") as file:
            content = csv.reader(file.readlines())
        log_e = []
        temperature = []

        next(content)
        for line in content:
            log_e.append(float(line[0]))
            temperature.append(float(line[1]))

        ax.plot(range(len(log_e)), log_e, ",", color="#1f77b4", alpha=0.1)
        if not temp_plotted:
            ax2.semilogy(range(len(temperature)), temperature, "r-", label="T")
            temp_plotted = True

    ax.set_xlabel("step")
    ax.set_ylabel("log(E)")
    ax2.set_ylabel("log(T)")
    fig.suptitle("Log(E) of Simulated Annealing")
    plt.legend()
    ax.set_xlim(-50, len(log_e))
    if save:
        plt.savefig(f"./results/plots/simulated_annealing_{asctime()}.png")
    plt.show()


@app.command()
def lahc_hist_size(save: bool = False) -> None:
    folder = "./results/lahc_hist_size"
    data: dict[str, dict[str, list[float | int]]] = {}

    best: None | tuple[str, float] = None
    for filename in filter(lambda name: name[-4:] == "json", os.listdir(folder)):
        with open(folder + "/" + filename, "r") as file:
            content = json.load(file)
        history_size = int(find_floats(filename)[1])

        log_e = content["log_e"]
        if not best or log_e > best[1]:
            best = (filename, log_e)

        if "_a_" in filename:
            data.setdefault(f"{history_size}_a", {}).setdefault("log_e", []).append(
                float(log_e)
            )
            data.setdefault(f"{history_size}_a", {}).setdefault("iccs", []).append(
                int(content["iccs_checked"])
            )
        else:
            data.setdefault(str(history_size), {}).setdefault("log_e", []).append(
                float(log_e)
            )
            data.setdefault(str(history_size), {}).setdefault("iccs", []).append(
                int(content["iccs_checked"])
            )
    assert best
    print(f"best: {best[0]} with {best[1]}")

    sorted_data = [x for x in data.items()]
    sorted_data = sorted(sorted_data, key=lambda x: int(x[0]))
    colors = plt.cm.tab10.colors  # type: ignore

    medians = []
    median_iccs = []
    hist_sizes = []
    for (name, points), color in zip(sorted_data, colors):
        log_e = np.array(points["log_e"])
        iccs = np.array(points["iccs"])
        plt.plot(iccs, log_e, "o", label=str(name), color=color, alpha=0.75)

        log_e_percentiles = np.percentile(log_e, PERCENTILE_SETTINGS)
        iccs_percentiles = np.percentile(iccs, PERCENTILE_SETTINGS)
        medians.append(log_e_percentiles[1])
        median_iccs.append(iccs_percentiles[1])
        hist_sizes.append(int(name))
        plt.errorbar(
            iccs_percentiles[1],
            log_e_percentiles[1],
            xerr=[
                [iccs_percentiles[1] - iccs_percentiles[0]],
                [iccs_percentiles[2] - iccs_percentiles[1]],
            ],
            yerr=[
                [log_e_percentiles[1] - log_e_percentiles[0]],
                [log_e_percentiles[2] - log_e_percentiles[1]],
            ],
            fmt="o",
            color=color,
            ms=9,
            mec="k",
            capsize=4,
            lw=2,
        )
    # fit_inverse_linear(medians, median_iccs)

    plt.legend()
    plt.xlabel("ICCs calculated")
    plt.ylabel("log(E)")
    plt.title("Late Acceptance Hill Climbing")
    add_runtime_axis("simulated_annealing")
    if save:
        plt.savefig(f"./results/plots/lahc_hist_size_{asctime()}.{EXPORT_FORMAT}")
    plt.show()

    for (name, points), color in zip(sorted_data, colors):
        log_e_ranked = np.array(points["log_e"])

        log_e_ranked.sort()
        probability = np.arange(0.0, 1.0, step=1 / len(log_e_ranked))
        # probability = np.arange(1 / len(log_e_ranked), 1.01, step=1 / len(log_e_ranked))
        plt.plot(-log_e_ranked, 1 - probability, "o-", color=color, label=str(name))
    plt.xscale("log")
    plt.yscale("log")
    plt.legend()
    if save:
        plt.savefig(f"./results/plots/lahc_loglog_{asctime()}.{EXPORT_FORMAT}")
    plt.show()

    log_e_hill_climbing(
        filename=f"./results/lahc_hist_size/log_e_{best[0][7:-5]}.csv", show=False
    )
    plt.xlim((60000, 62000))
    plt.ylim((-2.64e6, -2.6e6))
    if save:
        plt.savefig(f"./results/plots/lahc_hist_best_log_e_{asctime()}.{EXPORT_FORMAT}")
    plt.show()

    for (name, points), color in zip(sorted_data, colors):
        iccs = np.array(points["iccs"])
        plt.plot(
            [int(name) for _ in iccs],
            iccs,
            "o",
            label=str(name),
            color=color,
            alpha=0.75,
        )

        # log_e_percentiles = np.percentile(log_e, PERCENTILE_SETTINGS)
        iccs_percentiles = np.percentile(iccs, PERCENTILE_SETTINGS)

        plt.errorbar(
            int(name),
            iccs_percentiles[1],
            yerr=[
                [iccs_percentiles[1] - iccs_percentiles[0]],
                [iccs_percentiles[2] - iccs_percentiles[1]],
            ],
            fmt="o",
            color=color,
            ms=9,
            mec="k",
            capsize=4,
            lw=2,
        )

    x_range = [min(hist_sizes) * 0.995, max(hist_sizes) * 1.005]
    fit = linregress(hist_sizes, median_iccs)
    print(fit)
    fitline = lambda x: fit.slope * x + fit.intercept
    plt.plot(x_range, list(map(fitline, x_range)), "k--", label="linear fit")

    plt.legend()
    plt.xlabel("history queue size")
    plt.ylabel("ICCs calculated")
    plt.title("History size runtime dependence")
    if save:
        plt.savefig(f"./results/plots/lahc_lin_fit_{asctime()}.{EXPORT_FORMAT}")
    plt.show()


class MapToShape:
    def __init__(self, keys: list[str], values: list[str], names: list[str]) -> None:
        self.keys = keys
        self.values = values
        self.names = names

    def __call__(self, name: str) -> str:
        for key, value in zip(self.keys, self.values):
            if key in name:
                return value
        raise ValueError

    def plot_legend(self):
        for value, name in zip(self.values, self.names):
            plt.plot([], [], value, color="#00000000", ms=9, mec="k", lw=2, label=name)

    def plot_legend_custom(self, ax):
        for value, name in zip(self.values, self.names):
            ax.plot([], [], value, color="#00000000", ms=9, mec="k", lw=2, label=name)


class MapToColor:
    def __init__(
        self,
        keys: list[str],
        values: list[Any],
        names: list[str],
    ) -> None:
        self.keys = keys
        self.values = values
        self.names = names

    def __call__(self, name: str) -> Any:
        for key, value in zip(self.keys, self.values):
            if key in name:
                return value
        raise ValueError

    def plot_legend(self):
        for value, name in zip(self.values, self.names):
            plt.plot([], [], "s", color=value, label=name)

    def plot_legend_custom(self, ax):
        for value, name in zip(self.values, self.names):
            ax.plot([], [], "s", color=value, label=name)


@app.command()
def greedy(save: bool = False) -> None:
    folder = "./results/greedy"
    data: dict[str, dict[str, list[float | int]]] = {}

    best: None | tuple[str, float] = None
    for filename in filter(lambda name: name[-4:] == "json", os.listdir(folder)):
        with open(folder + "/" + filename, "r") as file:
            content = json.load(file)
        name = filename[15:-5]

        best_log_e = float(content["log_e"])
        if not best or best_log_e > best[1]:
            best = (name, best_log_e)
        data.setdefault(name, {}).setdefault("log_e", []).append(best_log_e)
        data.setdefault(name, {}).setdefault("iccs", []).append(
            int(content["iccs_checked"])
        )
    print(f"best: {best[0]} with {best[1]}")  # type: ignore

    sorted_data = [x for x in data.items()]
    sorted_data = sort_datapoints(sorted_data)
    colors = MapToColor(
        ["n_", "m", "c"], plt.cm.tab10.colors[0:3], ["None", "Merge", "Constructive"]  # type: ignore
    )

    shapes = MapToShape(["t", "l", "nr"], ["^", "s", "o"], ["Tabu", "Local", "None"])

    for name, points in sorted_data:
        log_e = np.array(points["log_e"])
        iccs = np.array(points["iccs"])
        plt.plot(iccs, log_e, shapes(name), color=colors(name), ms=9, mec="k", lw=2)

    colors.plot_legend()
    shapes.plot_legend()

    plt.legend()
    plt.xlabel("ICCs calculated")
    plt.ylabel("log(E)")
    plt.title("Greedy Strategy Comparison")
    add_runtime_axis("construct_beam")
    if save:
        plt.savefig(f"./results/plots/greedy_{asctime()}.{EXPORT_FORMAT}")
    plt.show()


@app.command()
def tabu(save: bool = False) -> None:
    folder = "./results/tabu_divergence"
    data: dict[str, dict[str, list[float | int]]] = {}

    for filename in filter(lambda name: name[-4:] == "json", os.listdir(folder)):
        with open(folder + "/" + filename, "r") as file:
            content = json.load(file)
        name = filename[7:-5]
        data.setdefault(name, {}).setdefault("log_e", []).append(
            float(content["log_e"])
        )
        data.setdefault(name, {}).setdefault("iccs", []).append(
            int(content["iccs_checked"])
        )

    sorted_data = [x for x in data.items()]
    sorted_data = sort_datapoints(sorted_data)
    colors = plt.cm.tab20.colors  # type: ignore

    best: None | tuple[str, float] = None
    for (name, points), color in zip(sorted_data, colors):

        log_e = np.array(points["log_e"])
        iccs = np.array(points["iccs"])

        best_log_e = log_e.max()
        if not best or best_log_e > best[1]:
            best = (name, best_log_e)

        plt.plot(iccs, log_e, "o", color=color, ms=9, mec="k", lw=2, label=name)
    plt.legend(ncols=2)
    plt.xlabel("ICCs calculated")
    plt.ylabel("log(E)")
    plt.title("Tabu list size")
    add_runtime_axis("construct_beam")
    if save:
        plt.savefig(f"./results/plots/tabu_{asctime()}.{EXPORT_FORMAT}")
    plt.show()

    # colors = chain(plt.cm.tab20c.colors, plt.cm.tab20b.colors)  # type: ignore

    for filename, color in zip(list_csvs(folder), colors):
        with open(folder + "/" + filename, "r") as file:
            content = csv.reader(file.readlines())
        next(content)

        name = filename[6:-4]

        log_e_list = []
        for solver, size, log_e in content:
            if not solver == "Constructive":
                log_e_list.append(float(log_e))
        plt.plot(range(len(log_e_list)), log_e_list, "-", color=color, label=name)
    plt.legend(ncols=4)
    plt.xlabel("step")
    plt.ylabel("log(E)")
    plt.title("Tabu list size trajectories")
    plt.ylim((-2410000, -2380000))
    if save:
        plt.savefig(f"./results/plots/tabu_trajectory_{asctime()}.{EXPORT_FORMAT}")
    plt.show()

    print(f"best: {best[0]} with {best[1]}")  # type: ignore


@app.command()
def tabu_2(save: bool = False) -> None:
    folder = "./results/tabu_divergence_lower"
    data: dict[str, dict[str, list[float | int]]] = {}

    for filename in filter(lambda name: name[-4:] == "json", os.listdir(folder)):
        with open(folder + "/" + filename, "r") as file:
            content = json.load(file)
        name = filename[7:-5]
        data.setdefault(name, {}).setdefault("log_e", []).append(
            float(content["log_e"])
        )
        data.setdefault(name, {}).setdefault("iccs", []).append(
            int(content["iccs_checked"])
        )

    sorted_data = [x for x in data.items()]
    sorted_data = sort_datapoints(sorted_data)

    best: None | tuple[str, float] = None
    for name, points in sorted_data:

        log_e = np.array(points["log_e"])
        iccs = np.array(points["iccs"])

        best_log_e = log_e.max()
        if not best or best_log_e > best[1]:
            best = (name, best_log_e)

        plt.plot(iccs, log_e, "o", ms=9, mec="k", lw=2, label=name)
    plt.legend(ncols=2)
    plt.xlabel("ICCs calculated")
    plt.ylabel("log(E)")
    plt.title("Exponential decay speed")
    add_runtime_axis("construct_beam")
    if save:
        plt.savefig(f"./results/plots/tabu2_{asctime()}.{EXPORT_FORMAT}")
    plt.show()

    colors = chain(plt.cm.tab20c.colors, plt.cm.tab20b.colors)  # type: ignore

    for filename in list_csvs(folder):
        with open(folder + "/" + filename, "r") as file:
            content = csv.reader(file.readlines())
        next(content)

        name = filename[6:-4]

        log_e_list = []
        for solver, size, log_e in content:
            if not solver == "Constructive":
                log_e_list.append(float(log_e))
        plt.plot(
            range(len(log_e_list)), log_e_list, "-", color=next(colors), label=name
        )
    plt.legend(ncols=4)
    plt.xlabel("ICCs calculated")
    plt.ylabel("log(E)")
    plt.title("Tabu list size trajectories")
    plt.ylim((-2430000, -2380000))
    add_runtime_axis("construct_beam")
    if save:
        plt.savefig(f"./results/plots/tabu2_trajectory_{asctime()}.{EXPORT_FORMAT}")
    plt.show()

    print(f"best: {best[0]} with {best[1]}")  # type: ignore


def list_csvs(folder):
    return sorted(
        list(filter(lambda name: name[-4:] == ".csv", os.listdir(folder))),
        key=lambda f: int(f[8:-4]),
    )  # type: ignore


@app.command()
def tabu_only(save: bool = False) -> None:
    folder = "./results/pure_tabu"
    data: dict[str, dict[str, list[float | int]]] = {}

    for filename in filter(lambda name: name[-4:] == "json", os.listdir(folder)):
        with open(folder + "/" + filename, "r") as file:
            content = json.load(file)
        name = filename[7:-5]
        data.setdefault(name, {}).setdefault("log_e", []).append(
            float(content["log_e"])
        )
        data.setdefault(name, {}).setdefault("iccs", []).append(
            int(content["iccs_checked"])
        )

    sorted_data = [x for x in data.items()]
    sorted_data = sort_datapoints(sorted_data)
    cmap = mpl.colormaps["gist_rainbow"]
    colors = cmap(np.linspace(0, 1, len(sorted_data)))
    norm = mpl.colors.Normalize(vmin=1, vmax=100)  # type: ignore
    colorizer = mpl.colorizer.Colorizer(norm=norm, cmap="gist_rainbow")  # type: ignore

    best: None | tuple[str, float] = None
    fig = plt.figure()
    for (name, points), color in zip(sorted_data, colors):

        log_e = np.array(points["log_e"])
        iccs = np.array(points["iccs"])

        best_log_e = log_e.max()
        if not best or best_log_e > best[1]:
            best = (name, best_log_e)

        plt.plot(iccs, log_e, "o", color=color, ms=9, mec="k", lw=2)

    plt.xlabel("ICCs calculated")
    plt.ylabel("log(E)")
    plt.title("Tabu only strategy")
    fig.colorbar(mpl.colorizer.ColorizingArtist(colorizer), ax=plt.gca(), label="list size")  # type: ignore
    add_runtime_axis("construct_beam")
    if save:
        plt.savefig(f"./results/plots/tabu_only_{asctime()}.{EXPORT_FORMAT}")
    plt.show()
    print(f"best: {best[0]} with {best[1]}")  # type: ignore

    fig = plt.figure()
    for filename, color in zip(list_csvs(folder), colors):
        with open(folder + "/" + filename, "r") as file:
            content = csv.reader(file.readlines())
        next(content)

        name = filename[6:-4]

        log_e_list = []
        for solver, size, log_e in content:
            log_e_list.append(float(log_e))

        if name == best[0]:  # type: ignore
            plt.plot(
                range(len(log_e_list)),
                log_e_list,
                "-",
                color="#000000",
                label=f"best: {name}",
            )
        else:
            plt.plot(range(len(log_e_list)), log_e_list, "-", color=color)

    plt.legend()
    plt.xlabel("ICCs calculated")
    plt.ylabel("log(E)")
    plt.title("Tabu only trajectories")
    plt.ylim((-2450000, -2380000))
    plt.xlim((-100, len(log_e_list) + 100))
    fig.colorbar(mpl.colorizer.ColorizingArtist(colorizer), ax=plt.gca(), label="list size")  # type: ignore
    add_runtime_axis("construct_beam")
    if save:
        plt.savefig(f"./results/plots/tabu_only_trajectory_{asctime()}.{EXPORT_FORMAT}")
    plt.show()


@app.command()
def merge_beam(save: bool = False) -> None:
    folder = "./results/merge_beam"
    data: dict[str, dict[str, list[float | int]]] = {}

    for filename in filter(lambda name: name[-4:] == "json", os.listdir(folder)):
        with open(folder + "/" + filename, "r") as file:
            content = json.load(file)
        name = filename[7:-5]
        data.setdefault(name, {}).setdefault("log_e", []).append(
            float(content["log_e"])
        )
        data.setdefault(name, {}).setdefault("iccs", []).append(
            int(content["iccs_checked"])
        )

    sorted_data = [x for x in data.items()]
    sorted_data = sort_datapoints(sorted_data)
    cmap = mpl.colormaps["gist_rainbow"]
    colors = cmap(np.linspace(0, 1, len(sorted_data)))
    norm = mpl.colors.Normalize(vmin=1, vmax=100)  # type: ignore
    colorizer = mpl.colorizer.Colorizer(norm=norm, cmap="gist_rainbow")  # type: ignore

    best: None | tuple[str, float] = None
    fig = plt.figure()
    for (name, points), color in zip(sorted_data, colors):

        log_e = np.array(points["log_e"])
        iccs = np.array(points["iccs"])

        best_log_e = log_e.max()
        if not best or best_log_e > best[1]:
            best = (name, best_log_e)

        plt.plot(iccs, log_e, "o", color=color, ms=9, mec="k", lw=2, label=name)

    plt.xlabel("ICCs calculated")
    plt.ylabel("log(E)")
    plt.title("Merge beam size")
    fig.colorbar(mpl.colorizer.ColorizingArtist(colorizer), ax=plt.gca(), label="beam size")  # type: ignore
    add_runtime_axis("construct_beam")
    if save:
        plt.savefig(f"./results/plots/merge_beam_{asctime()}.{EXPORT_FORMAT}")
    plt.show()
    print(f"best: {best[0]} with {best[1]}")  # type: ignore


@app.command()
def prove_greedy_time_dependence(save: bool = False):
    prove_time_dependence(save, "./results/construct_beam", "Greedy", dataset="mnist11")
    prove_time_dependence(
        save, "./results/construct_beam", "Greedy 196 variables", dataset="mnist14"
    )
    prove_time_dependence(
        save, "./results/construct_beam", "Greedy 484 variables", dataset="mnist22"
    )


@app.command()
def construct_beam(save: bool = False) -> None:
    folder = "./results/construct_beam"
    data: dict[str, dict[str, list[float | int]]] = {}

    for filename in filter(lambda name: name[-4:] == "json", os.listdir(folder)):
        with open(folder + "/" + filename, "r") as file:
            content = json.load(file)
        name = filename[7:-5]
        if "mnist11" not in name:
            continue
        data.setdefault(name, {}).setdefault("log_e", []).append(
            float(content["log_e"])
        )
        data.setdefault(name, {}).setdefault("iccs", []).append(
            int(content["iccs_checked"])
        )

    sorted_data = [x for x in data.items()]
    sorted_data = sort_datapoints(sorted_data)
    cmap = mpl.colormaps["gist_rainbow"]
    colors = cmap(np.linspace(0, 1, len(sorted_data)))
    norm = mpl.colors.Normalize(vmin=1, vmax=100)  # type: ignore
    colorizer = mpl.colorizer.Colorizer(norm=norm, cmap="gist_rainbow")  # type: ignore

    best: None | tuple[str, float] = None
    fig = plt.figure()
    for (name, points), color in zip(sorted_data, colors):

        log_e = np.array(points["log_e"])
        iccs = np.array(points["iccs"])

        best_log_e = log_e.max()
        if not best or best_log_e > best[1]:
            best = (name, best_log_e)

        plt.plot(iccs, log_e, "o", color=color, ms=9, mec="k", lw=2)

    plt.xlabel("ICCs calculated")
    plt.ylabel("log(E)")
    plt.title("Constructive beam size")
    fig.colorbar(mpl.colorizer.ColorizingArtist(colorizer), ax=plt.gca(), label="beam size")  # type: ignore
    add_runtime_axis("construct_beam")
    if save:
        plt.savefig(f"./results/plots/construct_beam_{asctime()}.{EXPORT_FORMAT}")
    plt.show()
    print(f"best: {best[0]} with {best[1]}")  # type: ignore


@app.command()
def construct_order(save: bool = False) -> None:
    folder = "./results/construct_beam_orders"
    data: dict[str, dict[str, list[float | int]]] = {}

    for filename in filter(lambda name: name[-4:] == "json", os.listdir(folder)):
        with open(folder + "/" + filename, "r") as file:
            content = json.load(file)
        name = filename[7:-5]
        data.setdefault(name, {}).setdefault("log_e", []).append(
            float(content["log_e"])
        )
        data.setdefault(name, {}).setdefault("iccs", []).append(
            int(content["iccs_checked"])
        )

    sorted_data = [x for x in data.items()]
    sorted_data = sort_datapoints(sorted_data)
    cmap = mpl.colormaps["gist_rainbow"]
    colors = cmap(np.linspace(0, 1, len(sorted_data)))
    norm = mpl.colors.Normalize(vmin=1, vmax=100)  # type: ignore
    colorizer = mpl.colorizer.Colorizer(norm=norm, cmap="gist_rainbow")  # type: ignore
    shapes = MapToShape(
        ["fb", "bf", "vf", "vl", "gr"],
        ["o", "^", "s", "d", "*"],
        ["front to back", "back to front", "variance first", "variance last", "greedy"],
    )

    best: None | tuple[str, float] = None
    fig = plt.figure()
    for (name, points), color in zip(sorted_data, colors):
        # if "gr" in name:
        #     continue
        log_e = np.array(points["log_e"])
        iccs = np.array(points["iccs"])

        best_log_e = log_e.max()
        if not best or best_log_e > best[1]:
            best = (name, best_log_e)

        plt.plot(iccs, log_e, shapes(name), color=color, ms=9, mec="k", lw=2)
    shapes.plot_legend()

    plt.xlabel("ICCs calculated")
    plt.ylabel("log(E)")
    plt.title("Constructive orders")
    plt.legend()
    fig.colorbar(mpl.colorizer.ColorizingArtist(colorizer), ax=plt.gca(), label="beam size")  # type: ignore
    add_runtime_axis("construct_beam")
    if save:
        plt.savefig(f"./results/plots/construct_beam_{asctime()}.{EXPORT_FORMAT}")
    plt.show()
    print(f"best: {best[0]} with {best[1]}")  # type: ignore


@app.command()
def local_beam(save: bool = False) -> None:
    folder = "./results/local_beam"
    data: dict[str, dict[str, list[float | int]]] = {}

    for filename in filter(lambda name: name[-4:] == "json", os.listdir(folder)):
        with open(folder + "/" + filename, "r") as file:
            content = json.load(file)
        name = filename[7:-5]
        data.setdefault(name, {}).setdefault("log_e", []).append(
            float(content["log_e"])
        )
        data.setdefault(name, {}).setdefault("iccs", []).append(
            int(content["iccs_checked"])
        )

    sorted_data = [x for x in data.items()]
    sorted_data = sort_datapoints(sorted_data)
    cmap = mpl.colormaps["gist_rainbow"]
    colors = cmap(np.linspace(0, 1, len(sorted_data)))
    norm = mpl.colors.Normalize(vmin=1, vmax=100)  # type: ignore
    colorizer = mpl.colorizer.Colorizer(norm=norm, cmap="gist_rainbow")  # type: ignore

    best: None | tuple[str, float] = None
    fig = plt.figure()
    for (name, points), color in zip(sorted_data, colors):

        log_e = np.array(points["log_e"])
        iccs = np.array(points["iccs"])

        best_log_e = log_e.max()
        if not best or best_log_e > best[1]:
            best = (name, best_log_e)

        plt.plot(iccs, log_e, "o", color=color, ms=9, mec="k", lw=2)

    plt.xlabel("ICCs calculated")
    plt.ylabel("log(E)")
    plt.title("Local beam size")
    fig.colorbar(mpl.colorizer.ColorizingArtist(colorizer), ax=plt.gca(), label="beam size")  # type: ignore
    add_runtime_axis("construct_beam")
    if save:
        plt.savefig(f"./results/plots/local_beam_{asctime()}.{EXPORT_FORMAT}")
    plt.show()
    print(f"best: {best[0]} with {best[1]}")  # type: ignore


@app.command()
def adaptive(save: bool = False) -> None:
    folder = "./results/adaptive_annealing"
    data: dict[str, dict[str, list[float | int]]] = {}

    best: None | tuple[str, float] = None
    for filename in filter(lambda name: name[-4:] == "json", os.listdir(folder)):
        with open(folder + "/" + filename, "r") as file:
            content = json.load(file)
        name = filename[7:-14]
        best_log_e = float(content["log_e"])
        data.setdefault(name, {}).setdefault("log_e", []).append(best_log_e)
        data.setdefault(name, {}).setdefault("iccs", []).append(
            int(content["iccs_checked"])
        )
        if not best or best_log_e > best[1]:
            best = (filename[7:-5], best_log_e)
    assert best

    sorted_data = [x for x in data.items()]
    sorted_data = sorted(sorted_data, key=lambda x: x[0])

    colors = MapToColor(
        ["0.004", "0.003", "0.002", "0.0015", "0.001", "0.0007", "0.0005"],
        plt.cm.tab10.colors[0:7],  # type: ignore
        ["0.004", "0.003", "0.002", "0.0015", "0.001", "0.0007", "0.0005"],
    )

    shapes = MapToShape(
        ["0.95", "0.85", "0.75"],
        ["o", "^", "P"],
        ["0.95", "0.85", "0.75"],
    )

    medians = []
    median_iccs = []
    for name, points in sorted_data:
        log_e = np.array(points["log_e"])
        iccs = np.array(points["iccs"])
        plt.plot(iccs, log_e, shapes(name), color=colors(name), alpha=0.75)

        log_e_percentiles = np.percentile(log_e, PERCENTILE_SETTINGS)
        iccs_percentiles = np.percentile(iccs, PERCENTILE_SETTINGS)
        medians.append(log_e_percentiles[1])
        median_iccs.append(iccs_percentiles[1])
        plt.errorbar(
            iccs_percentiles[1],
            log_e_percentiles[1],
            xerr=[
                [iccs_percentiles[1] - iccs_percentiles[0]],
                [iccs_percentiles[2] - iccs_percentiles[1]],
            ],
            yerr=[
                [log_e_percentiles[1] - log_e_percentiles[0]],
                [log_e_percentiles[2] - log_e_percentiles[1]],
            ],
            fmt=shapes(name),
            color=colors(name),
            ms=9,
            mec="k",
            capsize=4,
            lw=2,
        )
    colors.plot_legend()
    shapes.plot_legend()

    fit_inverse_linear(medians, median_iccs)

    plt.legend()
    plt.xlabel("ICCs calculated")
    plt.ylabel("log(E)")
    plt.title("Adaptive annealing")
    add_runtime_axis("simulated_annealing")
    if save:
        plt.savefig(f"./results/plots/adaptive_annealing_{asctime()}.{EXPORT_FORMAT}")
    plt.show()

    print(f"best: {best[0]} with {best[1]}")

    log_e_annealing(
        filename=f"./results/adaptive_annealing/log_e_{best[0]}.csv", show=False
    )
    if save:
        plt.savefig(
            f"./results/plots/adaptive_annealing_best_log_e_{asctime()}.{EXPORT_FORMAT}"
        )
    plt.show()


def fit_inverse_linear(medians, median_iccs):
    inv_model = models.Model(lambda x, a, c: a / (x**1) + c)
    icc_array = np.array(median_iccs)
    fit_result = inv_model.fit(
        medians,
        x=icc_array,
        a=-1e10,
        c=-2400000,
    )
    icc_array.sort()
    space = np.linspace(icc_array.min(), icc_array.max(), 1000)
    plt.plot(space, fit_result.eval(x=space), "k--")
    print(fit_result.fit_report())

    invlin_model = models.Model(lambda x, a, b, c: a / (x + b) + c)
    fit_result_lin = invlin_model.fit(
        medians,
        x=icc_array,
        a=-1e10,
        b=0,
        c=-2400000,
    )
    icc_array.sort()
    space = np.linspace(icc_array.min(), icc_array.max(), 1000)
    plt.plot(space, fit_result.eval(x=space), "r--")
    print(fit_result_lin.fit_report())


STEPS = {"-1": 8192, "-0": 16384, "+1": 32768, "+2": 65536}


def shuffle_tag(name: str) -> str | None:
    """Extracts '-1', '-0', '+1' or '+2' from a group name."""
    match = re.search(r"[-+]\d", name)
    return match.group(0) if match and match.group(0) in STEPS else None


def tabu_tag(name: str) -> str | None:
    """Extracts '-1', '-0', '+1' or '+2' from a group name."""
    match = re.search(r"_t_[0-9]+\d", name)
    return match.group(0) if match else None


def draw_group_boxes(
    boxes: dict[str, tuple[list[float], list[float]]], pad: float = 0.02
) -> None:
    """Dashed box + label around all points of each shuffle group."""
    ax = plt.gca()
    all_x = [x for xs, _ in boxes.values() for x in xs]
    all_y = [y for _, ys in boxes.values() for y in ys]
    pad_x = (max(all_x) - min(all_x)) * pad
    pad_y = (max(all_y) - min(all_y)) * pad

    for tag, (xs, ys) in sorted(boxes.items(), key=lambda item: STEPS[item[0]]):
        x0, x1 = min(xs) - pad_x, max(xs) + pad_x
        y0, y1 = min(ys) - pad_y, max(ys) + pad_y
        ax.add_patch(
            Rectangle(
                (x0, y0),
                x1 - x0,
                y1 - y0,
                fill=False,
                linestyle="--",
                edgecolor="k",
                linewidth=1.2,
                zorder=0,
            )
        )
        ax.text(
            (x0 + x1) / 2,
            y1 + pad_y * 0.5,
            f"{STEPS[tag]:,} steps",
            ha="center",
            va="bottom",
            fontsize="small",
        )
    ax.margins(y=0.1)  # leave room for the labels
    ax.autoscale_view()


@app.command()
def parallel_tempering(save: bool = False) -> None:
    folders = [
        "./results/parallel_tempering",
        # "./results/parallel_tempering_boost_variable",
        # "./results/parallel_tempering_hotter_peak",
        # "./results/parallel_tempering_colder_peak",
        # "./results/parallel_tempering_random_swaps"
        # "./results/parallel_tempering_tabu",
    ]
    data: dict[str, dict[str, list[float | int]]] = {}

    best: None | tuple[str, float, str] = None
    for folder in folders:
        for filename in filter(lambda name: name[-4:] == "json", os.listdir(folder)):
            with open(folder + "/" + filename, "r") as file:
                content = json.load(file)
            name = filename[7:-14]
            best_log_e = float(content["log_e"])
            data.setdefault(name, {}).setdefault("log_e", []).append(best_log_e)
            data.setdefault(name, {}).setdefault("iccs", []).append(
                int(content["iccs_checked"])
            )

            with open(folder + "/mcm_id_" + filename[7:-5] + ".csv", "r") as file:
                mcm_data = list(csv.reader(file.readlines()))
            last_point = mcm_data.pop()
            pool = last_point[-1]
            counter = 1
            total = len(mcm_data)
            while True:
                if not mcm_data.pop()[-1] == pool:
                    break
                counter += 1
            data.setdefault(name, {}).setdefault("pool_stagnation", []).append(
                counter / total
            )

            for s in ["32_", "64_", "128_", "256_", "512_", "1024_"]:
                name = name.replace(s, "xxx_")
            data.setdefault(name, {}).setdefault("log_e", []).append(best_log_e)
            data.setdefault(name, {}).setdefault("iccs", []).append(
                int(content["iccs_checked"])
            )

            if not best or best_log_e > best[1]:
                best = (filename[7:-5], best_log_e, filename)
    assert best

    print(f"best: {best[0]} with {best[1]}")  # type: ignore

    sorted_data = [x for x in data.items()]
    sorted_data = sorted(sorted_data, key=lambda x: x[0])

    colors = MapToColor(
        ["32", "64", "128", "256", "512", "1024"],
        plt.cm.tab10.colors[0:6],  # type: ignore
        ["32", "64", "128", "256", "512", "1024"],
    )

    shapes = MapToShape(
        ["e", "i", "l"],
        ["o", "^", "*"],
        ["exponential", "inverse linear", "linear"],
    )

    boxes: dict[str, tuple[list[float], list[float]]] = {}
    for name, points in sorted_data:
        if "xxx" in name:
            continue
        log_e = np.array(points["log_e"])
        iccs = np.array(points["iccs"])

        tag = shuffle_tag(name)
        if tag is not None:
            xs, ys = boxes.setdefault(tag, ([], []))
            xs.extend(iccs.tolist())
            ys.extend(log_e.tolist())

        plt.plot(iccs, log_e, shapes(name), color=colors(name), alpha=0.75, ms=5)

        log_e_percentiles = np.percentile(log_e, PERCENTILE_SETTINGS)
        iccs_percentiles = np.percentile(iccs, PERCENTILE_SETTINGS)
        plt.errorbar(
            iccs_percentiles[1],
            log_e_percentiles[1],
            xerr=[
                [iccs_percentiles[1] - iccs_percentiles[0]],
                [iccs_percentiles[2] - iccs_percentiles[1]],
            ],
            yerr=[
                [log_e_percentiles[1] - log_e_percentiles[0]],
                [log_e_percentiles[2] - log_e_percentiles[1]],
            ],
            fmt=shapes(name),
            color=colors(name),
            ms=7,
            mec="k",
            capsize=4,
            lw=2,
        )
    draw_group_boxes(boxes)
    colors.plot_legend()
    shapes.plot_legend()

    plt.legend()
    plt.xlabel("ICCs calculated")
    plt.ylabel("log(E)")
    plt.title("Parallel tempering swap amount")
    add_runtime_axis("parallel_tempering_timing")
    if save:
        plt.savefig(f"./results/plots/parallel_tempering_{asctime()}.{EXPORT_FORMAT}")
    plt.show()

    colors = MapToColor(
        ["-1", "-0", "+1", "+2"],
        plt.cm.tab10.colors[0:4],  # type: ignore
        ["8,192 steps", "16,384 steps", "32,768 steps", "65,536 steps"],
        # ["b_16", "b_128", "-1", "-0", "+1", "+2"],
        # plt.cm.tab10.colors[0:6],  # type: ignore
        # ["smaller boost", "bigger boost", "8,192 steps", "16,384 steps", "32,768 steps", "65,536 steps"],
    )
    for name, points in sorted_data:
        if "xxx" not in name:
            continue
        log_e = np.array(points["log_e"])
        iccs = np.array(points["iccs"])

        tag = shuffle_tag(name)

        plt.plot(iccs, log_e, shapes(name), color=colors(name), alpha=0.75, ms=5)

        log_e_percentiles = np.percentile(log_e, PERCENTILE_SETTINGS)
        iccs_percentiles = np.percentile(iccs, PERCENTILE_SETTINGS)
        plt.errorbar(
            iccs_percentiles[1],
            log_e_percentiles[1],
            xerr=[
                [iccs_percentiles[1] - iccs_percentiles[0]],
                [iccs_percentiles[2] - iccs_percentiles[1]],
            ],
            yerr=[
                [log_e_percentiles[1] - log_e_percentiles[0]],
                [log_e_percentiles[2] - log_e_percentiles[1]],
            ],
            fmt=shapes(name),
            color=colors(name),
            ms=7,
            mec="k",
            capsize=1,
            lw=2,
        )
    colors.plot_legend()
    shapes.plot_legend()

    plt.legend()
    plt.xlabel("ICCs calculated")
    plt.ylabel("log(E)")
    plt.title("Parallel tempering swap amount with swap counts merged")
    add_runtime_axis("parallel_tempering_timing")
    if save:
        plt.savefig(
            f"./results/plots/parallel_tempering_merged_swaps_{asctime()}.{EXPORT_FORMAT}"
        )
    plt.show()

    par_temp_pools(
        filepath_ids=f"./results/parallel_tempering/mcm_id_{best[0]}.csv",
        filepath_log_e=f"./results/parallel_tempering/log_e_{best[0]}.csv",
        show=False,
    )
    if save:
        plt.savefig(
            f"./results/plots/parallel_tempering_best_pools_{asctime()}.{EXPORT_FORMAT}"
        )
    plt.show()
    par_temp_log_e(
        filepath_ids=f"./results/parallel_tempering/mcm_id_{best[0]}.csv",
        filepath_log_e=f"./results/parallel_tempering/log_e_{best[0]}.csv",
        show=False,
    )
    if save:
        plt.savefig(
            f"./results/plots/parallel_tempering_best_log_e_{asctime()}.{EXPORT_FORMAT}"
        )
    plt.show()


@app.command()
def parallel_stagnation(save: bool = False) -> None:
    folders = [
        "./results/parallel_tempering",
        # "./results/parallel_tempering_hotter_peak",
        # "./results/parallel_tempering_colder_peak",
        # "./results/parallel_tempering_random_swaps",
        # "./results/parallel_tempering_tabu",
    ]
    data: dict[str, dict[str, list[float | int]]] = {}

    for folder in folders:
        for filename in filter(lambda name: name[-4:] == "json", os.listdir(folder)):
            with open(folder + "/" + filename, "r") as file:
                content = json.load(file)
            name = filename[7:-14]
            best_log_e = float(content["log_e"])
            data.setdefault(name, {}).setdefault("log_e", []).append(best_log_e)
            data.setdefault(name, {}).setdefault("iccs", []).append(
                int(content["iccs_checked"])
            )

            with open(folder + "/mcm_id_" + filename[7:-5] + ".csv", "r") as file:
                mcm_data = list(csv.reader(file.readlines()))
            last_point = mcm_data.pop()
            pool = last_point[-1]
            counter = 1
            total = len(mcm_data)
            while True:
                if not mcm_data.pop()[-1] == pool:
                    break
                counter += 1
            data.setdefault(name, {}).setdefault("pool_stagnation", []).append(
                counter / total
            )

            for s in ["32_", "64_", "128_", "256_", "512_", "1024_"]:
                name = name.replace(s, "xxx_")
            data.setdefault(name, {}).setdefault("log_e", []).append(best_log_e)
            data.setdefault(name, {}).setdefault("iccs", []).append(
                int(content["iccs_checked"])
            )
            data.setdefault(name, {}).setdefault("pool_stagnation", []).append(
                counter / total
            )

    sorted_data = [x for x in data.items()]
    sorted_data = sorted(sorted_data, key=lambda x: x[0])
    cmap = mpl.colormaps["gist_rainbow"]
    norm = mpl.colors.Normalize(vmin=0, vmax=1)  # type: ignore
    colorizer = mpl.colorizer.Colorizer(norm=norm, cmap="gist_rainbow")  # type: ignore

    shapes = MapToShape(
        ["e", "i", "l"],
        ["o", "^", "*"],
        ["exponential", "inverse linear", "linear"],
    )
    fig = plt.figure()
    total, above_half = 0, 0
    for name, points in sorted_data:
        if "xxx" not in name:
            continue
        log_e = np.array(points["log_e"])
        iccs = np.array(points["iccs"])
        stagnations = np.array(points["pool_stagnation"])
        median = np.percentile(stagnations, 50)
        print(f"{name} = {median}")
        total += len(stagnations)
        above_half += sum([1 for x in stagnations if x > 0.5])

        tag = shuffle_tag(name)

        for le, ic, stag in zip(log_e, iccs, stagnations):
            plt.plot(ic, le, shapes(name), color=cmap(stag), alpha=0.75, ms=5)
    print(f"{above_half/total} above a half")
    shapes.plot_legend()

    plt.legend()
    plt.xlabel("ICCs calculated")
    plt.ylabel("log(E)")
    plt.title("Parallel tempering stagnation fraction")
    fig.colorbar(mpl.colorizer.ColorizingArtist(colorizer), ax=plt.gca(), label="stagnation fraction")  # type: ignore
    add_runtime_axis("parallel_tempering_timing")
    if save:
        plt.savefig(
            f"./results/plots/parallel_stagnation_plot_{asctime()}.{EXPORT_FORMAT}"
        )
    plt.show()

    colors = MapToColor(
        # ["h", "c", "-1", "-0", "+1", "+2"],
        # plt.cm.tab10.colors[0:6],  # type: ignore
        # ["hotter","colder", "8,192 steps", "16,384 steps", "32,768 steps", "65,536 steps"],
        ["-1", "-0", "+1", "+2"],
        plt.cm.tab10.colors[0:4],  # type: ignore
        ["8,192 steps", "16,384 steps", "32,768 steps", "65,536 steps"],
    )
    for name, points in sorted_data:
        if "xxx" not in name:
            continue
        stagnations = np.array(points["pool_stagnation"])
        stagnations.sort()
        plt.plot(
            np.linspace(0, 1, len(stagnations)),
            stagnations,
            shapes(name) + "-",
            color=colors(name),
        )
    shapes.plot_legend()
    colors.plot_legend()
    plt.legend()
    plt.xlabel("run percentile")
    plt.ylabel("stagnation fraction")
    plt.title("Stagnation fractions in order")
    plt.xlim((-0.01, 1.01))
    plt.ylim((-0.02, 1.02))
    if save:
        plt.savefig(
            f"./results/plots/parallel_stagnation_lines_{asctime()}.{EXPORT_FORMAT}"
        )
    plt.show()

    for name, points in sorted_data:
        if "xxx" not in name:
            continue
        stagnations = np.array(points["pool_stagnation"])
        log_e = np.array(points["log_e"])

        plt.plot(log_e, stagnations, shapes(name), color=colors(name))
    shapes.plot_legend()
    colors.plot_legend()
    plt.legend()
    plt.xlabel("log(E)")
    plt.ylabel("stagnation fraction")
    plt.title("Stagnation fraction compared to log(E)")
    if save:
        plt.savefig(
            f"./results/plots/parallel_stagnation_log_e_{asctime()}.{EXPORT_FORMAT}"
        )
    plt.show()


def strip_swaps(f: str):
    f = f[7:-14]
    for s in ["32_", "64_", "128_", "256_", "512_", "1024_"]:
        f = f.replace(s, "xxx_")
    return f


# dataset folder -> (filename-to-group-name function, folder used for the runtime fit)
PERCENTILE_DATASETS: dict[str, tuple[Any, str, str]] = {
    "greedy": (lambda f: f[15:-5], "construct_beam", "Greedy Algorithms"),
    "adaptive_annealing": (
        lambda f: f[7:-14],
        "simulated_annealing",
        "Adaptive Annealing",
    ),
    "parallel_tempering": (
        strip_swaps,
        "parallel_tempering_timing",
        "Parallel Tempering",
    ),
    "simulated_annealing_shapes": (
        lambda f: f[7:-14],
        "simulated_annealing",
        "Simulated Annealing",
    ),
    "lahc_hist_size": (
        lambda f: str(int(find_floats(f)[1])) + ("_a" if "_a_" in f else ""),
        "simulated_annealing",
        "Late Acceptance Hill Climbing",
    ),
}


def load_time_fit(folder: str):
    """Same linear fit (time_seconds vs ICCs) as prove_time_dependence."""
    time_seconds = []
    iccs_covered = []
    for filename in filter(lambda name: name[-4:] == "json", os.listdir(folder)):
        with open(folder + "/" + filename, "r") as file:
            content = json.load(file)
        if folder == "./results/construct_beam" and not "mnist11" in filename:
            continue
        time_seconds.append(float(content["time_seconds"]))
        iccs_covered.append(int(content["iccs_checked"]))
    return linregress(iccs_covered, time_seconds)


@cache
def cached_time_fit(time_folder: str):
    return load_time_fit(f"./results/{time_folder}")


def add_runtime_axis(time_folder: str) -> None:
    """Adds a top x-axis with the extrapolated runtime to the current axes."""
    ax = plt.gca()
    fit = cached_time_fit(time_folder)
    secax = ax.secondary_xaxis(
        "top",
        functions=(
            lambda iccs: fit.slope * iccs + fit.intercept,
            lambda seconds: (seconds - fit.intercept) / fit.slope,
        ),
    )
    secax.set_xlabel("extrapolated runtime (s)")
    secax.xaxis.set_major_formatter(FuncFormatter(lambda x, _: f"{x:.0f}"))

    # full y numbers instead of "-2.38" + "1e6" offset text, which collides with the top axis
    ax.yaxis.set_major_formatter(FuncFormatter(lambda y, _: f"{y:.0f}"))
    ax.yaxis.get_offset_text().set_visible(False)


def collect_percentile_points(
    folder: str,
    namer,
    resample,
) -> list[tuple[str, np.ndarray, np.ndarray]]:
    """Returns, per group in `folder`, the (iccs, log_e) 25/50/75 percentiles."""
    data: dict[str, dict[str, list[float | int]]] = {}
    for filename in filter(lambda name: name[-4:] == "json", os.listdir(folder)):
        with open(folder + "/" + filename, "r") as file:
            content = json.load(file)
        name = namer(filename)
        data.setdefault(name, {}).setdefault("log_e", []).append(
            float(content["log_e"])
        )
        data.setdefault(name, {}).setdefault("iccs", []).append(
            int(content["iccs_checked"])
        )
    if resample:
        for name, points in data.items():
            resample_points(name, points["iccs"], points["log_e"])

    return [
        (
            name,
            np.percentile(points["iccs"], PERCENTILE_SETTINGS),
            np.percentile(points["log_e"], PERCENTILE_SETTINGS),
        )
        for name, points in data.items()
    ]


def resample_points(name: str, iccs: list[int | float], log_e: list[int | float]):
    rd.seed(name)
    resampled_iccs = []
    resampled_log_e = []
    sample_amount = 6
    for i in range(len(iccs) * 100):
        samples = rd.choices(range(len(iccs)), k=sample_amount)
        longest = max(samples, key=lambda i: iccs[i])
        best = max(samples, key=lambda i: log_e[i])
        resampled_iccs.append(iccs[longest])
        resampled_log_e.append(log_e[best])
    iccs[:] = resampled_iccs[:]
    log_e[:] = resampled_log_e[:]


def plot_percentiles_all_datasets(
    save: bool = False,
    ylim: tuple[float, float] | None = None,
    suffix: str = "",
    runtime: bool = False,
    resample: bool = False,
    larger: bool = False,
) -> None:
    base = "./results"
    if larger:
        plt.figure(figsize=FIGSIZE_LARGER)

    # greedy keeps its own colors (tab10[0:3]) and shapes, as in the greedy plot
    greedy_colors = MapToColor(
        ["n_", "m", "c"],
        plt.cm.tab10.colors[0:3],  # type: ignore
        ["Greedy: None", "Greedy: Merge", "Greedy: Constructive"],
    )
    greedy_shapes = MapToShape(
        ["t", "l", "nr"],
        ["^", "s", "o"],
        ["Greedy: Tabu", "Greedy: Local", "Greedy: None"],
    )

    # other datasets use the remaining tab10 colors so they don't clash with greedy
    other_colors = iter([plt.cm.tab10.colors[i] for i in [3, 4, 8, 9]])  # type: ignore
    dataset_colors = {
        dataset: (None if dataset == "greedy" else next(other_colors))
        for dataset in PERCENTILE_DATASETS
    }

    fits: dict[str, Any] = {}
    greedy_plotted = False
    for dataset, (namer, time_folder, display_name) in PERCENTILE_DATASETS.items():
        is_greedy = dataset == "greedy"
        folder = f"{base}/{dataset}"
        if not os.path.isdir(folder):
            print(f"skipping {dataset}: folder not found")
            continue

        if runtime:
            if time_folder not in fits:
                time_path = f"{base}/{time_folder}"
                if not os.path.isdir(time_path):
                    print(f"skipping {dataset}: timing folder {time_folder} not found")
                    continue
                fits[time_folder] = load_time_fit(time_path)
            fit = fits[time_folder]

        should_resample = resample and not dataset == "parallel_tempering"
        for i, (name, iccs_p, log_e_p) in enumerate(
            collect_percentile_points(folder, namer, should_resample)
        ):
            if is_greedy and not resample:
                point_color = greedy_colors(name)
                point_shape = greedy_shapes(name)
                label = None  # greedy is covered by the color/shape legend below
                greedy_plotted = True
            else:
                point_color = dataset_colors[dataset]
                point_shape = "o"
                label = display_name if i == 0 else None

            if runtime:
                x_p = np.sort(fit.slope * iccs_p + fit.intercept)
            else:
                x_p = iccs_p

            if is_greedy:
                if not resample:
                    plt.plot(
                        x_p[1],
                        log_e_p[1],
                        point_shape,
                        color=point_color,
                        ms=7,
                        lw=2 if is_greedy else 1.5,
                        alpha=1.0,
                        mec="w",
                    )
            else:
                plt.errorbar(
                    x_p[1],
                    log_e_p[1],
                    xerr=[[x_p[1] - x_p[0]], [x_p[2] - x_p[1]]],
                    yerr=[[log_e_p[1] - log_e_p[0]], [log_e_p[2] - log_e_p[1]]],
                    fmt=point_shape,
                    color=point_color,
                    ms=7,
                    capsize=3,
                    lw=2 if is_greedy else 1.5,
                    alpha=1.0,
                    label=label,
                    mec="w",
                    elinewidth=0.75,
                    capthick=0.75,
                )

    if greedy_plotted:
        greedy_colors.plot_legend()
        greedy_shapes.plot_legend()

    plt.legend()
    plt.xlabel("extrapolated runtime (s)" if runtime else "ICCs calculated")
    plt.ylabel("log(E)")
    if not runtime:
        plt.title(
            "Percentile points of all datasets" + (" resampled" if resample else "")
        )
    else:
        plt.title(
            "Percentile points runtime compensated" + (" resampled" if resample else "")
        )
    if ylim is not None:
        plt.ylim(ylim)
        plt.xlim(left=0)
    if save:
        file_name = "percentiles_runtime" if runtime else "percentiles_all"
        file_name += "_resampled" if resample else ""
        plt.savefig(f"./results/plots/{file_name}{suffix}_{asctime()}.{EXPORT_FORMAT}")
    plt.show()


ZOOM_YLIM = (-2_440_000, -2_380_000)


@app.command()
def percentiles_all(save: bool = False) -> None:
    plot_percentiles_all_datasets(save)


@app.command()
def percentiles_all_zoomed(save: bool = False) -> None:
    plot_percentiles_all_datasets(save, ylim=ZOOM_YLIM, suffix="_zoomed")


@app.command()
def percentiles_runtime(
    save: bool = False,
    zoomed: bool = False,
    resample: bool = False,
    larger: bool = False,
) -> None:
    plot_percentiles_all_datasets(
        save,
        ylim=ZOOM_YLIM if zoomed else None,
        suffix="_zoomed" if zoomed else "",
        runtime=True,
        resample=resample,
        larger=larger,
    )


@app.command()
def all(save: bool = False):
    prove_greedy_time_dependence(save)
    prove_annealing_time_dependence(save)
    prove_parallel_time_dependence(save)

    greedy(save)
    tabu(save)
    tabu_only(save)
    merge_beam(save)
    construct_beam(save)

    plot_sa(save)
    sa_exp_decay(save)
    sa_shapes(save)

    lahc_hist_size(save)
    adaptive(save)
    parallel_tempering(save)

    percentiles_all(save)
    percentiles_all_zoomed(save)
    percentiles_runtime(save)
    percentiles_runtime(save, zoomed=True)


if __name__ == "__main__":
    app()
