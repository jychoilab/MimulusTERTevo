#!/usr/bin/env python3

import argparse
import os
import sys

import pandas as pd
import numpy as np
import matplotlib
matplotlib.use("Agg")  # no display on a cluster node
import matplotlib.pyplot as plt
from scipy.stats import mannwhitneyu


# --------------------------------------------------
# INPUT
# --------------------------------------------------

parser = argparse.ArgumentParser(
    description="Normalize TRAP product counts to E. coli spike-in coverage, test and plot."
)
parser.add_argument(
    "infile", nargs="?", default="TRAP_read_counts.tsv",
    help="Tab-separated table with columns Sample, TR1_reads, TR2_reads, "
         "Combined_E_coli_coverage (default: TRAP_read_counts.tsv)"
)
parser.add_argument(
    "--outdir", default=".",
    help="Directory for the output tables and PDFs (default: current directory)"
)
args = parser.parse_args()

infile = args.infile
outdir = args.outdir
os.makedirs(outdir, exist_ok=True)


# --------------------------------------------------
# LOAD DATA
# --------------------------------------------------

df = pd.read_csv(
    infile,
    sep="\t"
)

required = ["Sample", "TR1_reads", "TR2_reads", "Combined_E_coli_coverage"]
missing = [c for c in required if c not in df.columns]
if missing:
    sys.exit(f"ERROR: {infile} is missing column(s): {', '.join(missing)}")

if not (df["Combined_E_coli_coverage"] > 0).all():
    bad = df.loc[~(df["Combined_E_coli_coverage"] > 0), "Sample"].tolist()
    sys.exit(f"ERROR: E. coli coverage is zero or missing for: {', '.join(map(str, bad))}")


# --------------------------------------------------
# Normalize TRAP products
# --------------------------------------------------

df["TR1_plus_TR2"] = (
    (df["TR1_reads"] + df["TR2_reads"]) /
    df["Combined_E_coli_coverage"]
)


df["TR1"] = (
    df["TR1_reads"] /
    df["Combined_E_coli_coverage"]
)


df["TR2"] = (
    df["TR2_reads"] /
    df["Combined_E_coli_coverage"]
)


df.to_csv(
    os.path.join(outdir, "TRAP_normalized_input.tsv"),
    sep="\t",
    index=False
)

# log10 of zero is -inf, which silently breaks the bar heights and error bars
for col in ["TR1_plus_TR2", "TR1", "TR2"]:
    bad = df.loc[~(df[col] > 0), "Sample"].tolist()
    if bad:
        sys.exit(
            f"ERROR: {col} is zero or missing for: {', '.join(map(str, bad))}. "
            "log10 is undefined for these samples; remove them or decide on a pseudocount first."
        )



# --------------------------------------------------
# Species
# --------------------------------------------------

df["Species"] = (
    df["Sample"]
    .str.extract("(car|lew|ver)", expand=False)
)

# a sample whose name has none of car/lew/ver used to be dropped from the plots without notice
unassigned = df.loc[df["Species"].isna(), "Sample"].tolist()
if unassigned:
    sys.exit(f"ERROR: cannot tell the species (car/lew/ver) from sample name(s): {', '.join(map(str, unassigned))}")


species_order = [
    "car",
    "lew",
    "ver"
]


species_labels = [
    "Cardinalis",
    "Lewisii",
    "Verbenaceus"
]



# --------------------------------------------------
# Statistics
# --------------------------------------------------

def p_to_star(p):

    if p < 0.0001:
        return "****"
    elif p < 0.001:
        return "***"
    elif p < 0.01:
        return "**"
    elif p < 0.05:
        return "*"
    else:
        return "ns"



# every test that is run, written to TRAP_mannwhitney_tests.tsv at the end
stats_rows = []


def run_test(measure, sp1, sp2, g1, g2):

    u, p = mannwhitneyu(
        g1,
        g2,
        alternative="two-sided"
    )

    stats_rows.append({
        "Measure": measure,
        "Group1": sp1,
        "Group2": sp2,
        "n1": len(g1),
        "n2": len(g2),
        "U": u,
        "p_value": p,
        "Stars": p_to_star(p)
    })

    return p



def add_sig(ax, x1, x2, y, text, color="black"):

    h = 0.08

    ax.plot(
        [x1, x1, x2, x2],
        [y, y+h, y+h, y],
        linewidth=1.5,
        color=color
    )


    ax.text(
        (x1+x2)/2,
        y+h,
        text,
        ha="center",
        va="bottom",
        fontsize=11,
        color=color
    )



# --------------------------------------------------
# Plot 1: TR1 + TR2 combined
# --------------------------------------------------

def plot_TR1_plus_TR2(with_stars):


    temp = df.copy()

    temp["log10"] = np.log10(
        temp["TR1_plus_TR2"]
    )


    means = []
    sds = []


    for sp in species_order:

        values = temp[
            temp["Species"] == sp
        ]["log10"]

        means.append(values.mean())
        sds.append(values.std())



    fig, ax = plt.subplots(
        figsize=(7,6)
    )


    x = np.arange(3)


    ax.bar(
        x,
        means,
        yerr=sds,
        capsize=5,
        color="lightgray",
        edgecolor="black",
        linewidth=1.8
    )


    # replicate points

    for i,sp in enumerate(species_order):

        values = temp[
            temp["Species"] == sp
        ]["log10"]


        ax.scatter(
            np.repeat(i,len(values)),
            values,
            color="black",
            s=35,
            zorder=3
        )


    ax.set_xticks(x)

    ax.set_xticklabels(
        species_labels
    )


    ax.set_xlabel("")


    ax.set_ylabel(
        "Normalized TRAP products\n(log10 reads per 1× bacterial genome coverage)",
        fontsize=12
    )


    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)


    if with_stars:


        # start above both the error bars and the highest replicate point
        ymax=max(max(means)+max(sds), temp["log10"].max())+0.1


        for k in range(3):

            for j in range(k+1,3):

                g1=temp[
                    temp.Species==species_order[k]
                ]["log10"]


                g2=temp[
                    temp.Species==species_order[j]
                ]["log10"]


                p=run_test(
                    "TR1_plus_TR2",
                    species_order[k],
                    species_order[j],
                    g1,
                    g2
                )


                add_sig(
                    ax,
                    k,
                    j,
                    ymax,
                    p_to_star(p)
                )

                # one height per bracket: with ymax+k*0.25 the car-lew and
                # car-ver brackets were drawn at the same height, on top of
                # each other
                ymax+=0.25


    plt.tight_layout()


    outfile = (
        "TR1_plus_TR2_bar_log10_stars.pdf"
        if with_stars
        else
        "TR1_plus_TR2_bar_log10_clean.pdf"
    )


    plt.savefig(
        os.path.join(outdir, outfile),
        dpi=300,
        bbox_inches="tight"
    )

    plt.close()



# --------------------------------------------------
# Plot 2: TR1 vs TR2 grouped bars
# --------------------------------------------------

def plot_TR1_vs_TR2(with_stars):


    long=df.melt(

        id_vars=[
            "Sample",
            "Species"
        ],

        value_vars=[
            "TR1",
            "TR2"
        ],

        var_name="Condition",

        value_name="value"
    )


    long["log10"]=np.log10(
        long["value"]
    )


    colors={
        "TR1":"#ADD8E6",
        "TR2":"#800080"
    }


    fig,ax=plt.subplots(
        figsize=(8,6)
    )


    width=0.35


    x=np.arange(3)



    for idx,condition in enumerate(["TR1","TR2"]):


        means=[]
        sds=[]


        for sp in species_order:


            values=long[
                (long.Species==sp) &
                (long.Condition==condition)
            ]["log10"]


            means.append(values.mean())

            sds.append(values.std())



        shift=(-width/2 if condition=="TR1" else width/2)



        ax.bar(

            x+shift,

            means,

            width,

            yerr=sds,

            capsize=4,

            color=colors[condition],

            edgecolor="black",

            linewidth=1.5,

            label=condition
        )


        # points

        for i,sp in enumerate(species_order):


            values=long[
                (long.Species==sp) &
                (long.Condition==condition)
            ]["log10"]


            ax.scatter(

                np.repeat(
                    x[i]+shift,
                    len(values)
                ),

                values,

                color="black",

                s=30,

                zorder=3
            )



    ax.set_xticks(x)

    ax.set_xticklabels(
        species_labels
    )


    ax.set_xlabel("")


    ax.set_ylabel(
        "Normalized TRAP products\n(log10 reads per 1× bacterial genome coverage)",
        fontsize=12
    )


    ax.legend(
        frameon=False
    )


    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)



    if with_stars:


        ymax=long["log10"].max()+0.3


        for condition,color in colors.items():


            shift=(
                -width/2
                if condition=="TR1"
                else
                width/2
            )


            for i in range(3):

                for j in range(i+1,3):


                    g1=long[
                        (long.Species==species_order[i]) &
                        (long.Condition==condition)
                    ]["log10"]


                    g2=long[
                        (long.Species==species_order[j]) &
                        (long.Condition==condition)
                    ]["log10"]


                    p=run_test(
                        condition,
                        species_order[i],
                        species_order[j],
                        g1,
                        g2
                    )


                    add_sig(
                        ax,
                        i+shift,
                        j+shift,
                        ymax,
                        p_to_star(p),
                        color
                    )

                    ymax+=0.25



    plt.tight_layout()


    outfile = (
        "TR1_vs_TR2_bar_log10_stars.pdf"
        if with_stars
        else
        "TR1_vs_TR2_bar_log10_clean.pdf"
    )


    plt.savefig(
        os.path.join(outdir, outfile),
        dpi=300,
        bbox_inches="tight"
    )

    plt.close()



# --------------------------------------------------
# RUN
# --------------------------------------------------

plot_TR1_plus_TR2(False)
plot_TR1_plus_TR2(True)

plot_TR1_vs_TR2(False)
plot_TR1_vs_TR2(True)


# the p-values behind the stars (the plots only show the star code)
stats = pd.DataFrame(stats_rows)


def holm(pvals):
    """Holm step-down adjustment for one family of tests."""
    order = np.argsort(pvals)
    adjusted = np.empty(len(pvals))
    running = 0.0
    for rank, i in enumerate(order):
        running = max(running, (len(pvals) - rank) * pvals[i])
        adjusted[i] = min(1.0, running)
    return adjusted


# The stars on the plots use the unadjusted p-values, as published. p_holm
# corrects for the three pairwise species comparisons made for each measure.
stats["p_holm"] = np.nan
for measure in stats["Measure"].unique():
    rows = stats["Measure"] == measure
    stats.loc[rows, "p_holm"] = holm(stats.loc[rows, "p_value"].to_numpy())

stats.to_csv(
    os.path.join(outdir, "TRAP_mannwhitney_tests.tsv"),
    sep="\t",
    index=False
)


print("Finished generating TRAP bar plots.")
