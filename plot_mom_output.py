#!/usr/bin/env python3
"""Plot moment-method haze output from src_mom/main.f90."""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


AMU = 1.66054e-24
KB = 1.380649e-16
PI = np.pi


def positive_for_log(values):
    """Return positive finite values, masking non-positive entries for log plots."""
    values = np.asarray(values, dtype=float)
    return np.where(np.isfinite(values) & (values > 0.0), values, np.nan)


def load_moments(path):
    data = np.loadtxt(path)
    if data.ndim == 1:
        data = data[np.newaxis, :]
    if data.shape[1] < 2:
        raise ValueError(f"{path} must contain at least q0 and q1 columns")
    return data


def load_opacity(path):
    data = np.loadtxt(path)
    if data.ndim == 1:
        data = data[np.newaxis, :]
    if data.shape[1] % 3 != 0:
        raise ValueError(
            f"{path} must contain 3*n_wl columns: k_ext, ssa, and g"
        )
    n_wl = data.shape[1] // 3
    return data[:, :n_wl], data[:, n_wl : 2 * n_wl], data[:, 2 * n_wl :]


def default_wavelength_grid():
    wl_edges = np.array(
        [0.260, 0.420, 0.610, 0.850, 1.320, 2.020, 2.500, 3.500, 4.400, 8.70, 20.00, 324.68]
    )
    return 0.5 * (wl_edges[1:] + wl_edges[:-1])


def haze_radius_micron(q0, q1, mu=2.33, rho_d=1.0):
    """Mean haze radius in micron, matching the calculation in src_mom/main.f90."""
    q_ratio = np.divide(
        q1,
        q0,
        out=np.full_like(q1, np.nan, dtype=float),
        where=q0 > 0.0,
    )
    mean_mass = q_ratio * mu * AMU
    radius_cm = ((3.0 * mean_mass) / (4.0 * PI * rho_d)) ** (1.0 / 3.0)
    return radius_cm * 1.0e4


def atmosphere_number_density(pressure_pa=2.0e-1, temperature=950.0):
    """Atmospheric number density in cm^-3, matching src_mom/main.f90."""
    return (pressure_pa * 10.0) / (KB * temperature)


def build_parser():
    parser = argparse.ArgumentParser(
        description="Plot q0, q1, number density, and mean haze radius versus time."
    )
    parser.add_argument(
        "input",
        nargs="?",
        default="mom_test.txt",
        help="Fortran output file with q columns, default: mom_test.txt",
    )
    parser.add_argument(
        "--dt",
        type=float,
        default=100.0,
        help="Time step between rows in seconds, default: 100.0",
    )
    parser.add_argument(
        "--time-unit",
        choices=("seconds", "hours", "days"),
        default="days",
        help="Unit for the x-axis, default: days",
    )
    parser.add_argument(
        "--mu",
        type=float,
        default=2.33,
        help="Mean molecular weight used by main.f90, default: 2.33",
    )
    parser.add_argument(
        "--rho-d",
        type=float,
        default=1.0,
        help="Haze material density in g cm^-3, default: 1.0",
    )
    parser.add_argument(
        "--pressure",
        type=float,
        default=2.0e-1,
        help="Pressure in Pa used to convert q0 to number density, default: 2.0e-1",
    )
    parser.add_argument(
        "--temperature",
        type=float,
        default=950.0,
        help="Temperature in K used to convert q0 to number density, default: 950.0",
    )
    parser.add_argument(
        "--output",
        "-o",
        help="Optional moment figure path. If omitted, show figures on screen.",
    )
    parser.add_argument(
        "--opacity-input",
        default="mom_opac_test.txt",
        help="Opacity output file, default: mom_opac_test.txt",
    )
    parser.add_argument(
        "--opacity-output",
        help="Optional opacity figure path. If omitted, show figures on screen.",
    )
    parser.add_argument(
        "--no-opacity",
        action="store_true",
        help="Only plot the moment output.",
    )
    return parser


def time_axis(n_rows, dt, time_unit, start_index=0):
    unit_scale = {"seconds": 1.0, "hours": 3600.0, "days": 86400.0}[time_unit]
    return (np.arange(n_rows, dtype=float) + start_index) * dt / unit_scale


def plot_moments(data, time, input_path, args):
    q0 = data[:, 0]
    q1 = data[:, 1]
    n_h = q0 * atmosphere_number_density(
        pressure_pa=args.pressure,
        temperature=args.temperature,
    )
    r_h = haze_radius_micron(q0, q1, mu=args.mu, rho_d=args.rho_d)

    fig, axes = plt.subplots(4, 1, figsize=(8.0, 8.5), sharex=True, constrained_layout=True)

    axes[0].plot(time, positive_for_log(q0), color="tab:blue", lw=1.6)
    axes[0].set_ylabel("q0")
    axes[0].set_yscale("log")
    axes[0].grid(True, which="both", alpha=0.3)

    axes[1].plot(time, positive_for_log(q1), color="tab:orange", lw=1.6)
    axes[1].set_ylabel("q1")
    axes[1].set_yscale("log")
    axes[1].grid(True, which="both", alpha=0.3)

    axes[2].plot(time, positive_for_log(n_h), color="tab:green", lw=1.6)
    axes[2].set_ylabel("n_h [cm^-3]")
    axes[2].set_yscale("log")
    axes[2].grid(True, which="both", alpha=0.3)

    axes[3].plot(time, positive_for_log(r_h), color="tab:red", lw=1.6)
    axes[3].set_ylabel("r_h [micron]")
    axes[3].set_xlabel(f"time [{args.time_unit}]")
    axes[3].set_yscale("log")
    axes[3].grid(True, which="both", alpha=0.3)

    fig.suptitle(input_path.name)
    return fig


def plot_opacity(k_ext, ssa, g, time, input_path, time_unit):
    wavelengths = default_wavelength_grid()
    n_wl = k_ext.shape[1]
    if wavelengths.size != n_wl:
        wavelengths = np.arange(1, n_wl + 1, dtype=float)
        labels = [f"wl {int(wl)}" for wl in wavelengths]
    else:
        labels = [f"{wl:g} micron" for wl in wavelengths]

    fig, axes = plt.subplots(3, 1, figsize=(8.0, 7.5), sharex=True, constrained_layout=True)
    cmap = plt.get_cmap("viridis", n_wl)

    for i in range(n_wl):
        color = cmap(i)
        axes[0].plot(time, positive_for_log(k_ext[:, i]), color=color, lw=1.2, label=labels[i])
        axes[1].plot(time, ssa[:, i], color=color, lw=1.2)
        axes[2].plot(time, g[:, i], color=color, lw=1.2)

    axes[0].set_ylabel("k_ext [cm^2 g^-1]")
    axes[0].set_yscale("log")
    axes[0].grid(True, which="both", alpha=0.3)

    axes[1].set_ylabel("ssa")
    axes[1].set_ylim(-0.02, 1.02)
    axes[1].grid(True, alpha=0.3)

    axes[2].set_ylabel("g")
    axes[2].set_ylim(-0.02, 1.02)
    axes[2].set_xlabel(f"time [{time_unit}]")
    axes[2].grid(True, alpha=0.3)

    axes[0].legend(
        title="wavelength",
        loc="upper left",
        bbox_to_anchor=(1.01, 1.0),
        borderaxespad=0.0,
        fontsize="small",
    )
    fig.suptitle(input_path.name)
    return fig


def main():
    args = build_parser().parse_args()
    input_path = Path(args.input)
    data = load_moments(input_path)

    moment_time = time_axis(data.shape[0], args.dt, args.time_unit)
    moment_fig = plot_moments(data, moment_time, input_path, args)

    opacity_fig = None
    opacity_path = Path(args.opacity_input)
    if not args.no_opacity:
        if opacity_path.exists():
            k_ext, ssa, g = load_opacity(opacity_path)
            opacity_time = time_axis(k_ext.shape[0], args.dt, args.time_unit, start_index=1)
            opacity_fig = plot_opacity(k_ext, ssa, g, opacity_time, opacity_path, args.time_unit)
        else:
            print(f"Opacity file not found: {opacity_path}")

    if args.output:
        moment_fig.savefig(args.output, dpi=200)
        print(f"Saved {args.output}")
    if args.opacity_output and opacity_fig is not None:
        opacity_fig.savefig(args.opacity_output, dpi=200)
        print(f"Saved {args.opacity_output}")

    if not args.output and not args.opacity_output:
        plt.show()


if __name__ == "__main__":
    main()
