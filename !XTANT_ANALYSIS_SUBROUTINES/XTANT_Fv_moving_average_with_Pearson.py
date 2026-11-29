#!/usr/bin/env python3

import numpy as np
import matplotlib.pyplot as plt
import argparse


def moving_average(y, window):
    """
    Compute moving average using a centered convolution.
    """
    kernel = np.ones(window) / window
    return np.convolve(y, kernel, mode="valid")


def main():
    parser = argparse.ArgumentParser(
        description="Plot force-velocity correlator and correlations with Tkin-Tconf."
    )

    parser.add_argument(
        "-w", "--window",
        type=int,
        default=30,
        help="Moving average window size (default: 30)"
    )

    parser.add_argument(
        "-i", "--input",
        default="OUTPUT_force_velocity_correlator.dat",
        help="Force-velocity correlator file"
    )

    parser.add_argument(
        "-t", "--tempfile",
        default="OUTPUT_atomic_temperatures.dat",
        help="Atomic temperatures file"
    )

    args = parser.parse_args()

    # ==========================================================
    # Read force-velocity correlator
    # ==========================================================

    data = np.loadtxt(args.input, comments="#")

    time_fv = data[:, 0]
    fv = data[:, 1]

    window = args.window
    if window > len(fv):
        print(
            f"WARNING: window ({window}) > number of points ({len(fv)}); "
            f"using window = {len(fv)}"
        )
        window = len(fv)

    fv_ma = moving_average(fv, window)

    offset = (window - 1) // 2
    time_ma = time_fv[offset:offset + len(fv_ma)]

    # ==========================================================
    # Plot Fv(t)
    # ==========================================================

    plt.figure(figsize=(5, 4))

    plt.plot(
        time_fv,
        fv,
        lw=1,
        alpha=0.5,
        label="Raw data"
    )

    plt.plot(
        time_ma,
        fv_ma,
        color="red",
        lw=1.5,
        label=f"{window}-point moving average"
    )

    plt.axhline(
        y=0.0,
        color="black",
        linestyle="-",
        linewidth=0.5,
        alpha=0.7
    )

    plt.xlabel("Time (fs)", fontsize=12)
    plt.ylabel("Force-velocity correlator (eV/fs)", fontsize=12)
    plt.title(r"$\langle \mathrm{Force}\cdot\mathrm{velocity} \rangle$")
    plt.legend()
    plt.tight_layout()

    plt.savefig(
        "OUT_Fv_moving_average.png",
        dpi=300,
        bbox_inches="tight"
    )

    # ==========================================================
    # Read temperatures
    # ==========================================================

    try:
        temp = np.loadtxt(args.tempfile, comments="#")

        t_temp = temp[:, 0]

        # OUTPUT_atomic_temperatures.dat:
        # column 1 = kinetic temperature
        # column 10 = configurational temperature

        Tkin = temp[:, 1]
        Tconf = temp[:, 10]

        dT = Tkin - Tconf

    except Exception as e:
        print(f"Could not read temperature file: {e}")
        return

    # ==========================================================
    # Interpolate dT onto Fv time grid
    # ==========================================================

    dT_interp = np.interp(time_fv, t_temp, dT)

    dT_ma = moving_average(dT_interp, window)

    # ==========================================================
    # Plot dT(t)
    # ==========================================================

    plt.figure(figsize=(5, 4))

    plt.plot(
        time_fv,
        dT_interp,
        lw=1,
        alpha=0.5,
        label=r"$T_{\rm kin}-T_{\rm conf}$"
    )

    plt.plot(
        time_ma,
        dT_ma,
        color="red",
        lw=1.5,
        label=f"{window}-point moving average"
    )

    plt.axhline(
        y=0.0,
        color="black",
        linestyle="-",
        linewidth=0.5,
        alpha=0.7
    )

    plt.xlabel("Time (fs)", fontsize=12)
    plt.ylabel(r"$T_{\rm kin}-T_{\rm conf}$ (K)", fontsize=12)
    plt.title(r"$T_{\rm kin}-T_{\rm conf}$")
    plt.legend()
    plt.tight_layout()

    plt.savefig(
        "OUT_Tkin_minus_Tconf.png",
        dpi=300,
        bbox_inches="tight"
    )

    # ==========================================================
    # Plot raw Fv vs dT
    # ==========================================================

    plt.figure(figsize=(5, 4))

    plt.scatter(
        dT_interp,
        fv,
        s=8,
        alpha=0.35
    )

    plt.axhline(
        y=0.0,
        color="black",
        linewidth=0.5
    )

    plt.xlabel(r"$T_{\rm kin}-T_{\rm conf}$ (K)", fontsize=12)
    plt.ylabel("Force-velocity correlator (eV/fs)", fontsize=12)

    plt.title(
        r"$\langle F\cdot v\rangle$ vs $(T_{\rm kin}-T_{\rm conf})$"
    )

    plt.tight_layout()

    plt.savefig(
        "OUT_Fv_vs_Tkin_minus_Tconf.png",
        dpi=300,
        bbox_inches="tight"
    )

    # ==========================================================
    # Correlation for moving averages
    # ==========================================================

    corr = np.corrcoef(dT_ma, fv_ma)[0, 1]

    print(
        f"Pearson correlation coefficient "
        f"(moving averages) = {corr:.4f}"
    )

    # ==========================================================
    # Plot moving-averaged Fv vs moving-averaged dT
    # ==========================================================

    plt.figure(figsize=(5, 4))

    plt.plot(
        dT_ma,
        fv_ma,
        "-o",
        markersize=3,
        lw=1
    )

    plt.axhline(
        y=0.0,
        color="black",
        linewidth=0.5
    )

    plt.xlabel(
        r"Moving average of $T_{\rm kin}-T_{\rm conf}$ (K)",
        fontsize=12
    )

    plt.ylabel(
        r"Moving average of $\langle F\cdot v\rangle$ (eV/fs)",
        fontsize=12
    )

    plt.title(
        r"Moving averages: "
        r"$\langle F\cdot v\rangle$ vs "
        r"$(T_{\rm kin}-T_{\rm conf})$"
    )

    plt.text(
        0.05,
        0.95,
        rf"Pearson $r = {corr:.4f}$",
        transform=plt.gca().transAxes,
        ha="left",
        va="top",
        fontsize=11,
        bbox=dict(
            facecolor="white",
            alpha=0.85,
            edgecolor="gray"
        )
    )

    plt.tight_layout()

    plt.savefig(
        "OUT_FvMA_vs_TkinMinusTconfMA.png",
        dpi=300,
        bbox_inches="tight"
    )

    print("\nCreated:")
    print("  OUT_Fv_moving_average.png")
    print("  OUT_Tkin_minus_Tconf.png")
    print("  OUT_Fv_vs_Tkin_minus_Tconf.png")
    print("  OUT_FvMA_vs_TkinMinusTconfMA.png")


if __name__ == "__main__":
    main()