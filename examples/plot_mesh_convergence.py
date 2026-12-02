"""Plot mesh-convergence CSV output and report observed slopes on fine meshes."""

import argparse
import csv
from collections import defaultdict
from math import fsum, log, sqrt

import matplotlib.pyplot as plt
from matplotlib.ticker import FuncFormatter, NullFormatter


def load_results(path):
    groups = defaultdict(list)
    with open(path, newline="", encoding="utf-8") as source:
        for row in csv.DictReader(source):
            groups[row["case"], row["mesh"], int(row["level"])].append(row)

    sequences = defaultdict(list)
    for (case, mesh, level), entries in sorted(
        groups.items(), key=lambda group: group[0][2]
    ):
        if len(entries) != 18:
            raise ValueError(
                f"{case}, {mesh}, level {level} has {len(entries)} of 18 coefficients"
            )
        residuals = []
        references = []
        for entry in entries:
            scale = float(entry["scale"])
            reference = float(entry["reference"])
            residuals.append((float(entry["computed"]) - reference) / scale)
            references.append(reference / scale)

        worst = max(
            (entry for entry in entries if entry["relative_error"]),
            key=lambda entry: float(entry["relative_error"]),
        )
        sequences[case, mesh].append(
            {
                "panels": int(entries[0]["panels"]),
                "h": float(entries[0]["h_over_l"]),
                "error": sqrt(
                    fsum(value**2 for value in residuals)
                    / fsum(value**2 for value in references)
                ),
                "worst": float(worst["relative_error"]),
                "mode": f"{worst['frequency']} {worst['force']}/{worst['motion']}",
            }
        )
    if not sequences:
        raise ValueError("CSV has no convergence data")
    return sequences


def observed_order(coarse, fine):
    return log(coarse["error"] / fine["error"]) / log(coarse["h"] / fine["h"])


def report(sequences):
    print("Case | Mesh | Panels | h/L | Matrix error | Worst entry | DOFs | Observed p")
    for (case, mesh), data in sequences.items():
        for index, point in enumerate(data):
            order = f"{observed_order(data[index - 1], point):.2f}" if index else "—"
            print(
                f"{case} | {mesh} | {point['panels']} | {point['h']:.5f} | "
                f"{point['error']:.3%} | {point['worst']:.3%} | {point['mode']} | {order}"
            )


def plot(sequences, output):
    titles = {
        "hemisphere": "Hemisphere",
        "prolate half spheroid": "Prolate half spheroid",
        "triaxial half ellipsoid": "Triaxial half ellipsoid",
        "rotated and shifted reference": "Rotated ellipsoid, offset reference",
    }
    mesh_styles = {
        "octahedral": ("Octahedral subdivision", "#1855a4", "o"),
        "cubed sphere": ("Cubed-sphere panels", "#a63d24", "s"),
    }
    cases = list(dict.fromkeys(case for case, _ in sequences))
    fig, axes = plt.subplots(2, 2, sharex=True, sharey=True, figsize=(9, 6.2))
    fig.subplots_adjust(
        left=0.123, bottom=0.18, right=0.973, top=0.84, hspace=0.35, wspace=0.14
    )
    for axis, case in zip(axes.flat, cases):
        for mesh, (label, color, marker) in mesh_styles.items():
            data = sequences.get((case, mesh))
            if data:
                axis.loglog(
                    [p["h"] for p in data],
                    [100 * p["error"] for p in data],
                    label=label,
                    color=color,
                    marker=marker,
                    linewidth=1.8,
                )
        axis.set_title(titles[case], loc="left", fontsize=11, fontweight="bold")
        axis.grid(which="major", color="#e0e4e9")
        axis.spines[["top", "right"]].set_visible(False)

    axes[0, 0].invert_xaxis()
    axes[0, 0].set_xticks([0.4, 0.2, 0.1, 0.05, 0.025])
    axes[0, 0].set_yticks([1, 2, 3, 4])
    axes[0, 0].get_xaxis().set_major_formatter(
        FuncFormatter(lambda value, _: f"{value:g}")
    )
    axes[0, 0].get_xaxis().set_minor_formatter(NullFormatter())
    axes[0, 0].get_yaxis().set_major_formatter(
        FuncFormatter(lambda value, _: f"{value:g}")
    )
    axes[0, 0].get_yaxis().set_minor_formatter(NullFormatter())
    fig.suptitle(
        "Added-mass mesh convergence",
        x=0.123,
        y=0.965,
        ha="left",
        fontsize=18,
        fontweight="bold",
    )
    fig.text(
        0.123,
        0.902,
        "Infinite-depth frequency limits compared with analytical solutions",
        fontsize=10,
    )
    fig.supxlabel("Mesh spacing h/L (finer to the right)", y=0.102, fontsize=10)
    fig.supylabel("Relative matrix error (%)", x=0.026, fontsize=10)
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(
        handles,
        labels,
        loc="lower center",
        ncols=2,
        frameon=False,
        bbox_to_anchor=(0.5, 0.017),
    )
    fig.savefig(output, dpi=200)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv")
    parser.add_argument("figure")
    args = parser.parse_args()
    results = load_results(args.csv)
    report(results)
    plot(results, args.figure)
