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
wl_max = 700
n_points = 1000

wavelengths_nm = np.linspace(wl_min, wl_max, n_points)

# Incident angle in degrees
incident_angle_deg = 8.0

# Stack definition:
# First and last media are semi-infinite.
# thicknesses in nm
#
# Example: air / layer1 / layer2 / substrate
#
# IMPORTANT:
# - First and last thickness must be np.inf
# - Number of thicknesses must match number of materials
stack = [
    {"name": "air",       "thickness_nm": np.inf, "csv": None,               "n_const": 1.0 + 0.0j},
    {"name": "film1",     "thickness_nm": 480.0,  "csv": ".venv/Lib/site-packages/tmm_fast/materials/a_TiO2_reduced_2_gaussian_vr4.txt",     "n_const": None},
    {"name": "film2",     "thickness_nm": 15.0,  "csv": ".venv/Lib/site-packages/tmm_fast/materials/Ti_P.B. Johnson.txt",     "n_const": None},
    {"name": "substrate", "thickness_nm": np.inf, "csv": ".venv/Lib/site-packages/tmm_fast/materials/Si_D.Franta.txt", "n_const": None},
]

# =========================================================
# FUNCTIONS
# =========================================================

def load_nk_function(file_path):
    """
    Reads nk file with format:
    wavelength(nm)   n   k
    (no header, whitespace separated)
    """

    # Load without header, whitespace-separated
    df = pd.read_csv(file_path, sep=r"\s+", header=None, engine="python")

    if df.shape[1] < 3:
        raise ValueError(f"{file_path} must have at least 3 columns: wavelength, n, k")

    wl = df.iloc[:, 0].values.astype(float)
    n = df.iloc[:, 1].values.astype(float)
    k = df.iloc[:, 2].values.astype(float)

    n_complex = n + 1j * k

    # Interpolation
    f_n = interp1d(wl, np.real(n_complex),
                   kind="linear",
                   bounds_error=False,
                   fill_value="extrapolate")

    f_k = interp1d(wl, np.imag(n_complex),
                   kind="linear",
                   bounds_error=False,
                   fill_value="extrapolate")

    return lambda wavelength_nm: f_n(wavelength_nm) + 1j * f_k(wavelength_nm)

def build_material_functions(stack):
    """
    For each material in the stack, build a function that returns n_complex(lambda).
    If csv is None, uses constant refractive index.
    """
    material_functions = []

    for layer in stack:
        if layer["csv"] is None:
            n_const = layer["n_const"]
            material_functions.append(lambda wl, n_const=n_const: n_const)
        else:
            material_functions.append(load_nk_function(layer["csv"]))

    return material_functions


def compute_reflectance_spectrum(stack, wavelengths_nm, incident_angle_deg):
    """
    Computes unpolarized reflectance spectrum R(lambda).
    """
    theta_rad = np.radians(incident_angle_deg)

    d_list = [layer["thickness_nm"] for layer in stack]
    nk_functions = build_material_functions(stack)

    R = np.zeros_like(wavelengths_nm, dtype=float)

    for i, wl in enumerate(wavelengths_nm):
        n_list = [f(wl) for f in nk_functions]

        # Unpolarized reflectance = average of s and p internally
        result = unpolarized_RT(n_list, d_list, theta_rad, wl)
        R[i] = result["R"]

    return R


# =========================================================
# MAIN
# =========================================================

if __name__ == "__main__":

    R = compute_reflectance_spectrum(stack, wavelengths_nm, incident_angle_deg)

    plt.figure(figsize=(8, 5))
    plt.plot(wavelengths_nm, R, linewidth=1.8)
    plt.xlabel("Wavelength (nm)")
    plt.ylabel("Reflectance")
    plt.title(f"Unpolarized Reflectance Spectrum at {incident_angle_deg:.1f}°")
    plt.grid(True, alpha=0.3)
    plt.tight_layout()
    plt.show()