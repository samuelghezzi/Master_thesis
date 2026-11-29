"""
SLS402 photon-flux and photon-flux-density calculation.

The input file must contain two tab-separated columns:
    Wavelength (nm)
    Relative Power (arbitrary units)

Method
------
1. Normalize the relative spectrum so that its integrated power over the
   manufacturer's UV specification band equals 0.16 W.
2. Integrate the calibrated spectrum over the wavelength range of interest.
3. Convert spectral optical power to photon flux using E_photon = h*c/lambda.
4. Divide the photon flux by the beam area to obtain the average photon
   flux density.

Important assumption
--------------------
The manufacturer gives 0.16 W over 200-400 nm, but the supplied spectrum
starts near 240 nm. By default, this script assumes that the unmeasured
200-240 nm contribution is zero. This may slightly overestimate the
calibrated power and photon flux in 240-350 nm if the lamp emits meaningful
power below 240 nm.
"""

from pathlib import Path
import math

import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator
import numpy as np
import pandas as pd


# ============================================================
# USER SETTINGS
# ============================================================

INPUT_FILE = Path("raw data.txt")

# Wavelength range of interest
TARGET_MIN_NM = 240.0
TARGET_MAX_NM = 387.0

# Manufacturer specification for SLS402
UV_SPEC_POWER_W = 0.16
UV_SPEC_MIN_NM = 240.0
UV_SPEC_MAX_NM = 400.0

# Beam geometry
OUTPUT_BEAM_DIAMETER_MM = 35.0
BEAM_DIVERGENCE_DEG = 3.2

# Distance from the output aperture to the sample.
# Use 0.0 if the quoted 35 mm diameter applies directly at the sample.
DISTANCE_FROM_OUTPUT_M = 0.0

# When the actual beam diameter has been measured at the sample,
# enter it here. It overrides the diameter calculated from divergence.
MEASURED_BEAM_DIAMETER_AT_SAMPLE_MM = None

# The 3.2 degree value is assumed to be the full divergence angle.
# Change to False if the manual defines it as a half-angle.
DIVERGENCE_IS_FULL_ANGLE = True

# The file begins near 240 nm, although the UV power specification
# covers 200-400 nm. True means missing spectral regions contribute zero.
ASSUME_MISSING_SPECTRAL_POWER_IS_ZERO = True

# The eventual loss due to the mirror
Mirror_loss = 0.9

# Losses of the solution
transmittance = 0.85
depth = 3
Solution_loss = (transmittance ** depth)

# total losses
total_losses = Mirror_loss * Solution_loss
print("The total efficiency is:")
print(total_losses)
# Area of the sample
Area_sample_cm = 1

# Plot settings
SHOW_PLOT = False
USE_LOG_Y_AXIS = True
PLOT_MIN_NM = 200.0
PLOT_MAX_NM = 2400.0
X_MAJOR_TICK_SPACING_NM = 200.0
X_MINOR_TICK_SPACING_NM = 100.0


# ============================================================
# PHYSICAL CONSTANTS
# ============================================================

H = 6.62607015e-34       # Planck constant, J s
C = 299_792_458.0        # speed of light, m/s
Q = 1.602176634e-19       # Charge of electron, Coulomb

# ============================================================
# HELPER FUNCTION
# ============================================================

def interval_with_exact_boundaries(
    x: np.ndarray,
    y: np.ndarray,
    lower: float,
    upper: float,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Return data inside [lower, upper], including interpolated values at
    the exact boundaries that lie inside the measured data range.

    Any portion outside the measured range is omitted. It can therefore
    be treated as zero only when the user explicitly accepts that assumption.
    """
    if lower >= upper:
        raise ValueError("The lower wavelength limit must be below the upper limit.")

    overlap_lower = max(lower, float(x.min()))
    overlap_upper = min(upper, float(x.max()))

    if overlap_lower >= overlap_upper:
        raise ValueError(
            f"The requested interval [{lower}, {upper}] nm does not overlap "
            f"the measured range [{x.min():.6f}, {x.max():.6f}] nm."
        )

    inside = (x > overlap_lower) & (x < overlap_upper)

    selected_x = np.concatenate(
        ([overlap_lower], x[inside], [overlap_upper])
    )
    selected_y = np.concatenate(
        (
            [np.interp(overlap_lower, x, y)],
            y[inside],
            [np.interp(overlap_upper, x, y)],
        )
    )

    return selected_x, selected_y


# ============================================================
# READ AND CLEAN THE DATA
# ============================================================

if not INPUT_FILE.exists():
    raise FileNotFoundError(f"Input file not found: {INPUT_FILE}")

df = pd.read_csv(INPUT_FILE, sep="\t", engine="python")
df.columns = df.columns.str.strip()

required_columns = {
    "Wavelength (nm)",
    "Relative Power (arbitrary units)",
}

missing_columns = required_columns.difference(df.columns)

if missing_columns:
    raise ValueError(
        "The file is missing the required columns: "
        + ", ".join(sorted(missing_columns))
        + f"\nColumns found: {list(df.columns)}"
    )

df = df.rename(
    columns={
        "Wavelength (nm)": "wavelength_nm",
        "Relative Power (arbitrary units)": "relative_power",
    }
)

df["wavelength_nm"] = pd.to_numeric(
    df["wavelength_nm"], errors="coerce"
)
df["relative_power"] = pd.to_numeric(
    df["relative_power"], errors="coerce"
)

df = df.dropna(subset=["wavelength_nm", "relative_power"])
df = df[df["wavelength_nm"] > 0]

# Average duplicate wavelength samples and sort the data.
df = (
    df.groupby("wavelength_nm", as_index=False)["relative_power"]
    .mean()
    .sort_values("wavelength_nm")
    .reset_index(drop=True)
)

if len(df) < 2:
    raise ValueError("The file does not contain enough valid spectral data.")

wavelength_nm = df["wavelength_nm"].to_numpy(dtype=float)
relative_power = df["relative_power"].to_numpy(dtype=float)

data_min_nm = float(wavelength_nm.min())
data_max_nm = float(wavelength_nm.max())


# ============================================================
# CHECK COVERAGE OF THE MANUFACTURER'S NORMALIZATION BAND
# ============================================================

normalization_band_is_incomplete = (
    UV_SPEC_MIN_NM < data_min_nm
    or UV_SPEC_MAX_NM > data_max_nm
)

if normalization_band_is_incomplete:
    message = (
        f"The manufacturer normalization band is "
        f"{UV_SPEC_MIN_NM:.1f}-{UV_SPEC_MAX_NM:.1f} nm, but the file covers "
        f"{data_min_nm:.4f}-{data_max_nm:.4f} nm."
    )

    if not ASSUME_MISSING_SPECTRAL_POWER_IS_ZERO:
        raise ValueError(
            message
            + "\nSet ASSUME_MISSING_SPECTRAL_POWER_IS_ZERO = True "
              "to treat the missing part as zero."
        )

    print("WARNING:", message)
    print(
        "WARNING: Missing portions of the normalization band are being "
        "treated as zero."
    )


# ============================================================
# NORMALIZE THE RELATIVE SPECTRUM TO 0.16 W OVER 200-400 nm
# ============================================================

norm_wavelength_nm, norm_relative_power = interval_with_exact_boundaries(
    wavelength_nm,
    relative_power,
    UV_SPEC_MIN_NM,
    UV_SPEC_MAX_NM,
)

relative_integral_norm = np.trapezoid(
    norm_relative_power,
    x=norm_wavelength_nm,
)

if relative_integral_norm <= 0:
    raise ValueError(
        "The relative-power integral in the normalization band is not positive."
    )

# Since integration is performed in nm, this factor converts the arbitrary
# relative values into spectral optical power density in W/nm.
calibration_factor_w_per_nm_per_au = (
    UV_SPEC_POWER_W / relative_integral_norm
)
spectral_power_w_per_nm = (
    relative_power * calibration_factor_w_per_nm_per_au
)


# ============================================================
# SELECT AND CALIBRATE THE INTERESTED TARGET WAVELENGTH RANGE
# ============================================================

target_wavelength_nm, target_relative_power = interval_with_exact_boundaries(
    wavelength_nm,
    relative_power,
    TARGET_MIN_NM,
    TARGET_MAX_NM,
)

target_spectral_power_w_per_nm = (
    target_relative_power * calibration_factor_w_per_nm_per_au
)

# Optical power in the selected wavelength interval.
target_optical_power_w = np.trapezoid(
    target_spectral_power_w_per_nm,
    x=target_wavelength_nm,
)


# ============================================================
# CALCULATE PHOTON FLUX
# ============================================================

target_wavelength_m = target_wavelength_nm * 1e-9

# Spectral photon flux:
#
# photon_flux_spectral = P_lambda / (h*c/lambda)
#                      = P_lambda * lambda / (h*c)
#
# P_lambda is in W/nm, so the result below is photons/(s nm).
spectral_photon_flux_per_s_per_nm = (
    target_spectral_power_w_per_nm
    * target_wavelength_m
    / (H * C)
)

# Total photon flux over the target interval, in photons/s.
photon_flux_per_s = np.trapezoid(
    spectral_photon_flux_per_s_per_nm,
    x=target_wavelength_nm,
)


# ============================================================
# CALCULATE THE BEAM DIAMETER AND AREA AT THE SAMPLE
# ============================================================

if MEASURED_BEAM_DIAMETER_AT_SAMPLE_MM is not None:
    if MEASURED_BEAM_DIAMETER_AT_SAMPLE_MM <= 0:
        raise ValueError(
            "MEASURED_BEAM_DIAMETER_AT_SAMPLE_MM must be positive."
        )

    beam_diameter_m = MEASURED_BEAM_DIAMETER_AT_SAMPLE_MM * 1e-3
    beam_diameter_source = "measured at sample"

else:
    if OUTPUT_BEAM_DIAMETER_MM <= 0:
        raise ValueError("OUTPUT_BEAM_DIAMETER_MM must be positive.")

    if DISTANCE_FROM_OUTPUT_M < 0:
        raise ValueError("DISTANCE_FROM_OUTPUT_M cannot be negative.")

    output_diameter_m = OUTPUT_BEAM_DIAMETER_MM * 1e-3
    divergence_rad = math.radians(BEAM_DIVERGENCE_DEG)

    if DIVERGENCE_IS_FULL_ANGLE:
        divergence_half_angle_rad = divergence_rad / 2.0
    else:
        divergence_half_angle_rad = divergence_rad

    beam_diameter_m = (
        output_diameter_m
        + 2.0
        * DISTANCE_FROM_OUTPUT_M
        * math.tan(divergence_half_angle_rad)
    )

    beam_diameter_source = "calculated from output diameter and divergence"

beam_area_m2 = math.pi * (beam_diameter_m / 2.0) ** 2
beam_area_cm2 = beam_area_m2 * 1e4


# ============================================================
# PHOTON FLUX DENSITY AND IRRADIANCE
# ============================================================

# These are spatial averages over the circular beam area.
average_photon_flux_density_per_m2_s = (
    photon_flux_per_s / beam_area_m2
)

average_photon_flux_density_per_cm2_s = (
    photon_flux_per_s / beam_area_cm2
)

average_irradiance_w_per_m2 = (
    target_optical_power_w / beam_area_m2
)

average_irradiance_w_per_cm2 = (
    target_optical_power_w / beam_area_cm2
)


# ============================================================
# USEFUL DERIVED VALUES
# ============================================================

if photon_flux_per_s > 0:
    mean_photon_energy_j = target_optical_power_w / photon_flux_per_s
    equivalent_wavelength_nm = H * C / mean_photon_energy_j * 1e9
else:
    mean_photon_energy_j = float("nan")
    equivalent_wavelength_nm = float("nan")

target_fraction_of_uv_power = target_optical_power_w / UV_SPEC_POWER_W


# ============================================================
# PRINT RESULTS
# ============================================================

print()
print("=" * 72)
print("SLS402 UV PHOTON-FLUX CALCULATION")
print("=" * 72)

print(f"Input file: {INPUT_FILE}")
print(f"Valid spectral rows: {len(df):,}")
print(
    f"Measured wavelength range: "
    f"{data_min_nm:.4f}-{data_max_nm:.4f} nm"
)
print()

print(
    f"Manufacturer UV power used for calibration: "
    f"{UV_SPEC_POWER_W:.6g} W over "
    f"{UV_SPEC_MIN_NM:.1f}-{UV_SPEC_MAX_NM:.1f} nm"
)
print(
    f"Measured overlap used for normalization: "
    f"{norm_wavelength_nm[0]:.4f}-{norm_wavelength_nm[-1]:.4f} nm"
)
print(
    f"Calibration factor: "
    f"{calibration_factor_w_per_nm_per_au:.8e} W/nm per a.u."
)
print()

print(
    f"Target wavelength range: "
    f"{TARGET_MIN_NM:.1f}-{TARGET_MAX_NM:.1f} nm"
)
print(
    f"Estimated optical power in target range: "
    f"{target_optical_power_w:.8e} W"
)
print(
    f"Fraction of specified UV power in target range: "
    f"{100.0 * target_fraction_of_uv_power:.4f}%"
)
print(
    f"Integrated photon flux: "
    f"{photon_flux_per_s:.8e} photons/s"
)
print(
    f"Power-weighted equivalent wavelength: "
    f"{equivalent_wavelength_nm:.3f} nm"
)
print()

print(
    f"Beam diameter at sample: "
    f"{beam_diameter_m * 1e3:.4f} mm "
    f"({beam_diameter_source})"
)
print(f"Beam area: {beam_area_m2:.8e} m²")
print(f"Beam area: {beam_area_cm2:.8e} cm²")
print()

print(
    f"Average photon flux density: "
    f"{average_photon_flux_density_per_m2_s:.8e} "
    f"photons/(s m²)"
)
print(
    f"Average photon flux density: "
    f"{average_photon_flux_density_per_cm2_s:.8e} "
    f"photons/(s cm²)"
)
print(
    f"Average irradiance in target range: "
    f"{average_irradiance_w_per_m2:.8e} W/m²"
)
print(
    f"Average irradiance in target range: "
    f"{average_irradiance_w_per_cm2:.8e} W/cm²"
)
average_photon_flux_sample = average_photon_flux_density_per_cm2_s * total_losses * Area_sample_cm
print(
    f"Average photon flux on the target considering the total losses: "
    f"{average_photon_flux_sample:.8e} photons/s"
)
average_current_sample = average_photon_flux_density_per_cm2_s * Q * 1e6
average_current_sample_losses = average_photon_flux_sample * Q * 1e6
print(
    f"Average max current from target if no losses are present: "
    f"{average_current_sample:.8e} uA/cm2"
)
print(
    f"Average max current from target considering the total losses: "
    f"{average_current_sample_losses:.8e} uA/cm2"
)

print()
print(
    "NOTE: Flux density is an average over a uniform circular beam. "
    "A nonuniform or Gaussian beam has a higher central value."
)


# ============================================================
# PLOT THE CALIBRATED UV SPECTRUM
# ============================================================

if SHOW_PLOT:
    positive = spectral_power_w_per_nm > 0

    fig, ax = plt.subplots(figsize=(10, 6))

    ax.plot(
        wavelength_nm[positive],
        spectral_power_w_per_nm[positive],
        label="Calibrated spectral power",
    )

    target_positive = target_spectral_power_w_per_nm > 0

    ax.fill_between(
        target_wavelength_nm[target_positive],
        target_spectral_power_w_per_nm[target_positive],
        alpha=0.3,
        label=(
            f"Integrated range: "
            f"{TARGET_MIN_NM:.0f}-{TARGET_MAX_NM:.0f} nm"
        ),
    )

    ax.set_xlim(PLOT_MIN_NM, PLOT_MAX_NM)

    if USE_LOG_Y_AXIS:
        ax.set_yscale("log")

    ax.xaxis.set_major_locator(
        MultipleLocator(X_MAJOR_TICK_SPACING_NM)
    )
    ax.xaxis.set_minor_locator(
        MultipleLocator(X_MINOR_TICK_SPACING_NM)
    )

    ax.set_xlabel("Wavelength (nm)")
    ax.set_ylabel("Spectral optical power (W/nm)")
    ax.set_title("SLS402 calibrated spectrum")
    ax.grid(True, which="both")
    ax.legend()
    fig.tight_layout()
    plt.savefig("SLS402_Relative_power_integration.jpeg", dpi=600 )
    plt.show()
