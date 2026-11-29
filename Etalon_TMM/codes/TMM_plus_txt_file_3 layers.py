import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.interpolate import interp1d
from tmm import unpolarized_RT

# =========================================================
# USER INPUTS
# =========================================================

# Wavelength range (nm)
wl_min = 200
wl_max = 1000
n_points = 1000

wavelengths_nm = np.linspace(wl_min, wl_max, n_points)

# Incident angle in degrees
incident_angle_deg = 8.0

# =========================================================
# EXPERIMENTAL DATA FILE
# =========================================================

experimental_file = "Annealed sample.txt"

# Select which column to plot
# Column 1 = first reflectance dataset
experimental_column = 1

# =========================================================
# STACK DEFINITION
# =========================================================

stack = [
    {"name": "air",
     "thickness_nm": np.inf,
     "csv": None,
     "n_const": 1.0 + 0.0j},

    {"name": "film1",
     "thickness_nm": 390.0,
     "csv": ".venv/Lib/site-packages/tmm_fast/materials/anatase_reduced_air.txt",
     "n_const": None},

    {"name": "film2",
     "thickness_nm": 50.0,
     "csv": ".venv/Lib/site-packages/tmm_fast/materials/Anatase_interpolated.txt",
     "n_const": None},

    {"name": "film3",
     "thickness_nm": 15.0,
     "csv": ".venv/Lib/site-packages/tmm_fast/materials/Ti_P.B. Johnson.txt",
     "n_const": None},

    {"name": "substrate",
     "thickness_nm": np.inf,
     "csv": ".venv/Lib/site-packages/tmm_fast/materials/Si_D.Franta.txt",
     "n_const": None},
]

tio2_thickness_nm = stack[1]["thickness_nm"]
Anatase_thickness_nm = stack[2]["thickness_nm"]
total_thickness_nm = Anatase_thickness_nm + tio2_thickness_nm
# =========================================================
# FUNCTIONS
# =========================================================

def load_nk_function(file_path):

    df = pd.read_csv(file_path,
                     sep=r"\s+",
                     header=None,
                     engine="python")

    wl = df.iloc[:, 0].values.astype(float)
    n = df.iloc[:, 1].values.astype(float)
    k = df.iloc[:, 2].values.astype(float)

    n_complex = n + 1j * k

    f_n = interp1d(
        wl,
        np.real(n_complex),
        kind="linear",
        bounds_error=False,
        fill_value="extrapolate"
    )

    f_k = interp1d(
        wl,
        np.imag(n_complex),
        kind="linear",
        bounds_error=False,
        fill_value="extrapolate"
    )

    return lambda wavelength_nm: (
        f_n(wavelength_nm) + 1j * f_k(wavelength_nm)
    )


def build_material_functions(stack):

    material_functions = []

    for layer in stack:

        if layer["csv"] is None:

            n_const = layer["n_const"]

            material_functions.append(
                lambda wl, n_const=n_const: n_const
            )

        else:

            material_functions.append(
                load_nk_function(layer["csv"])
            )

    return material_functions


def compute_reflectance_spectrum(
        stack,
        wavelengths_nm,
        incident_angle_deg
):

    theta_rad = np.radians(incident_angle_deg)

    d_list = [layer["thickness_nm"] for layer in stack]

    nk_functions = build_material_functions(stack)

    R = np.zeros_like(wavelengths_nm, dtype=float)

    for i, wl in enumerate(wavelengths_nm):

        n_list = [f(wl) for f in nk_functions]

        result = unpolarized_RT(
            n_list,
            d_list,
            theta_rad,
            wl
        )

        R[i] = result["R"]

    return R


# =========================================================
# LOAD EXPERIMENTAL DATA
# =========================================================

def load_experimental_data(file_path, column_index=1):

    # Read txt file
    df = pd.read_csv(
        file_path,
        sep=r"\s+",
        engine="python"
    )

    # First column = wavelength
    wavelength_exp = df.iloc[:, 0].values.astype(float)

    # Selected reflectance column
    reflectance_exp = df.iloc[:, column_index].values.astype(float)

    return wavelength_exp, reflectance_exp


# =========================================================
# MAIN
# =========================================================

if __name__ == "__main__":

    # =====================================================
    # Compute TMM
    # =====================================================

    R_model = compute_reflectance_spectrum(
        stack,
        wavelengths_nm,
        incident_angle_deg
    )

    # Convert TMM reflectance to percentage
    R_model_percent = R_model * 100

    # =====================================================
    # Load experimental data
    # =====================================================

    wl_exp, R_exp = load_experimental_data(
        experimental_file,
        experimental_column
    )

    # =====================================================
    # PLOT
    # =====================================================

    plt.figure(figsize=(9, 5))

    plt.plot(
        wavelengths_nm,
        R_model_percent,
        linewidth=2,
        label=f"TMM Model: Anatase mesoporous layer = {tio2_thickness_nm:.0f} nm; "
              f" Anatase compact layer  = {Anatase_thickness_nm: .0f} nm"
    )

    plt.plot(
        wl_exp,
        R_exp,
        linewidth=1.5,
        label="Experimental Data"
    )

    plt.xlabel("Wavelength (nm)", fontsize=16)
    plt.ylabel("Reflectance (%)", fontsize=16)

    plt.title(
        f"Reflectance Comparison at {incident_angle_deg:.1f}° "
        f"- Total TiO₂ thickness = {total_thickness_nm:.0f} nm",
        fontsize=17,
        pad=12
    )

    # Larger axis numbers
    plt.tick_params(
        axis="both",
        which="major",
        labelsize=14
    )

    plt.grid(True, alpha=0.3)
    plt.legend(fontsize=12)
    plt.ylim(0, 80)
    plt.tight_layout()
    plt.savefig('390Anatase_50layer.png', dpi=600)
    plt.show()
