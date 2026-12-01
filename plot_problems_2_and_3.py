"""Generate the wave-energy and turbulent wall-flow figures for ME 106."""

from pathlib import Path

import matplotlib
import numpy as np

matplotlib.use("Agg")
import matplotlib.pyplot as plt


def plot_wave_energy(output_directory):
    """Plot the model-to-prototype scaling at matched dimensionless inputs."""
    prototype_scale_ratio = 10.0
    prototype_wave_period_seconds = 9.0
    model_power_watts = 1.0

    model_wave_period_seconds = prototype_wave_period_seconds / np.sqrt(
        prototype_scale_ratio
    )
    prototype_power_watts = model_power_watts * prototype_scale_ratio**3.5
    scale_ratio = np.linspace(1, prototype_scale_ratio, 250)
    wave_period_seconds = model_wave_period_seconds * np.sqrt(scale_ratio)
    power_watts = model_power_watts * scale_ratio**3.5

    figure, (period_axis, power_axis) = plt.subplots(
        1, 2, figsize=(10, 4), layout="constrained"
    )
    period_axis.plot(scale_ratio, wave_period_seconds, color="#146D80")
    period_axis.scatter(
        [1, prototype_scale_ratio],
        [model_wave_period_seconds, prototype_wave_period_seconds],
        color="#146D80",
        zorder=3,
    )
    period_axis.set(
        title="Wave period",
        xlabel="Length relative to model",
        ylabel="Period (s)",
    )
    power_axis.semilogy(scale_ratio, power_watts, color="#AA502B")
    power_axis.scatter(
        [1, prototype_scale_ratio],
        [model_power_watts, prototype_power_watts],
        color="#AA502B",
        zorder=3,
    )
    power_axis.set(
        title="Power output",
        xlabel="Length relative to model",
        ylabel="Power output (W, log scale)",
    )
    for axis in (period_axis, power_axis):
        axis.set_xticks([1, 2, 4, 6, 8, 10])
        axis.grid(alpha=0.3)
    figure.savefig(output_directory / "wave_energy_scale_up.png", dpi=160)
    plt.close(figure)
    return model_wave_period_seconds, prototype_power_watts


def plot_turbulent_wall_velocity(output_directory):
    """Plot two smooth-wall approximations for the dimensionless velocity."""
    von_karman_constant = 0.41
    log_law_intercept = 5.2
    viscous_distance_plus = np.geomspace(0.1, 5, 150)
    log_distance_plus = np.geomspace(30, 300, 150)
    log_velocity_plus = (
        np.log(log_distance_plus) / von_karman_constant + log_law_intercept
    )

    figure, axis = plt.subplots(figsize=(8, 4.5), layout="constrained")
    axis.semilogx(
        viscous_distance_plus,
        viscous_distance_plus,
        color="#146D80",
        linewidth=2,
        label=r"Viscous sublayer  $u^+=y^+$",
    )
    axis.semilogx(
        log_distance_plus,
        log_velocity_plus,
        color="#AA502B",
        linewidth=2,
        label=r"Log-law region  $u^+=\ln(y^+)/0.41+5.2$",
    )
    axis.axvspan(5, 30, color="gray", alpha=0.15, label="Buffer layer")
    axis.set(
        title="Turbulent flow near a smooth wall",
        xlabel=r"Dimensionless wall distance, $y^+=yu_*/\nu$",
        ylabel=r"Dimensionless mean velocity, $u^+=\bar{u}/u_*$",
    )
    axis.grid(which="both", alpha=0.25)
    axis.legend(loc="upper left")
    figure.savefig(output_directory / "turbulent_wall_velocity.png", dpi=160)
    plt.close(figure)


if __name__ == "__main__":
    output_directory = Path(__file__).resolve().parent / "figures"
    output_directory.mkdir(exist_ok=True)
    model_period, prototype_power = plot_wave_energy(output_directory)
    plot_turbulent_wall_velocity(output_directory)
    print(f"Model wave period: {model_period:.2f} s")
    print(f"Prototype power: {prototype_power / 1_000:.2f} kW")
