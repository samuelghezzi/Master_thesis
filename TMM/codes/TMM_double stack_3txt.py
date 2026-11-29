import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.interpolate import interp1d
from tmm import unpolarized_RT


# =========================================================
# USER INPUTS
# =========================================================

wl_min = 200
wl_max = 1000
n_points = 1000

wavelengths_nm = np.linspace(wl_min, wl_max, n_points)

incident_angle_deg = 8.0

tio2_thickness_1 = 340
tio2_thickness_2 = 500

# =========================================================
# EXPERIMENTAL DATA FILES
# =========================================================

experimental_files = ["tio2_incident_Y.txt"]

experimental_column = 1   # column 0 = wavelength, column 1 = reflectance


# =========================================================
# STACK DEFINITION - MODEL 1
# =========================================================

stack_model_1 = [
    {
        "name": "air",
        "thickness_nm": np.inf,
        "csv": None,
        "n_const": 1.0 + 0.0j
    },
    {
        "name": "film1",
        "thickness_nm": tio2_thickness_1,
        "csv": ".venv/Lib/site-packages/tmm_fast/materials/a_TiO2.txt",
        "n_const": None
    },
    {
        "name": "film2",
        "thickness_nm": 15.0,
        "csv": ".venv/Lib/site-packages/tmm_fast/materials/Ti_P.B. Johnson.txt",
        "n_const": None
    },
    {
        "name": "substrate",
        "thickness_nm": np.inf,
        "csv": ".venv/Lib/site-packages/tmm_fast/materials/Si_D.Franta.txt",
        "n_const": None
    },
]


# =========================================================
# STACK DEFINITION - MODEL 2
# =========================================================

stack_model_2 = [
    {
        "name": "air",
        "thickness_nm": np.inf,
        "csv": None,
        "n_const": 1.0 + 0.0j
    },
    {
        "name": "film1",
        "thickness_nm": tio2_thickness_2,
        "csv": ".venv/Lib/site-packages/tmm_fast/materials/a_TiO2_reduced_2_vr3_interpol.txt",
        "n_const": None
    },
    {
        "name": "film2",
        "thickness_nm": 15.0,
        "csv": ".venv/Lib/site-packages/tmm_fast/materials/Ti_P.B. Johnson.txt",
        "n_const": None
    },
    {
        "name": "substrate",
        "thickness_nm": np.inf,
        "csv": ".venv/Lib/site-packages/tmm_fast/materials/Si_D.Franta.txt",
        "n_const": None
    },
]


# =========================================================
# MODEL LABELS
# =========================================================

model_1_label = "TMM model 1: Dense compact film"
model_2_label = "TMM model 2: Mesoporous film"


# =========================================================
# FUNCTIONS
# =========================================================

def load_nk_function(file_path):
    """
    Load wavelength-dependent n and k from a text file.

    Expected file format:
    column 0 = wavelength in nm
    column 1 = n
    column 2 = k
    """

    df = pd.read_csv(
        file_path,
        sep=r"\s+",
        header=None,
        engine="python"
    )

    if df.shape[1] < 3:
        raise ValueError(f"{file_path} must contain wavelength, n, k")

    wl = df.iloc[:, 0].values.astype(float)
    n = df.iloc[:, 1].values.astype(float)
    k = df.iloc[:, 2].values.astype(float)

    f_n = interp1d(
        wl,
        n,
        kind="linear",
        bounds_error=False,
        fill_value=(n[0], n[-1])
    )

    f_k = interp1d(
        wl,
        k,
        kind="linear",
        bounds_error=False,
        fill_value=(k[0], k[-1])
    )

    return lambda wavelength_nm: f_n(wavelength_nm) + 1j * f_k(wavelength_nm)


def build_material_functions(stack):
    """
    Build a list of refractive-index functions, one per layer.
    """

    material_functions = []

    for layer in stack:
        if layer["csv"] is None:
            n_const = layer["n_const"]
            material_functions.append(lambda wl, n_const=n_const: n_const)
        else:
            material_functions.append(load_nk_function(layer["csv"]))

    return material_functions


def compute_reflectance_spectrum(
    stack,
    wavelengths_nm,
    incident_angle_deg
):
    """
    Compute the unpolarized reflectance spectrum using TMM.
    """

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


def load_experimental_data(file_path, column_index=1):
    """
    Load experimental reflectance data.

    Expected file format:
    column 0 = wavelength
    selected column = reflectance
    """

    df = pd.read_csv(
        file_path,
        sep=r"\s+",
        engine="python"
    )

    if df.shape[1] <= column_index:
        raise ValueError(
            f"{file_path} does not have column index {column_index}"
        )

    wavelength_exp = df.iloc[:, 0].values.astype(float)
    reflectance_exp = df.iloc[:, column_index].values.astype(float)

    return wavelength_exp, reflectance_exp


def load_all_experimental_files(experimental_files, experimental_column):
    """
    Load up to 3 experimental files.
    """

    experimental_datasets = []

    if len(experimental_files) > 3:
        raise ValueError("Please use a maximum of 3 experimental files.")

    for file_path in experimental_files:
        wl_exp, R_exp = load_experimental_data(
            file_path,
            experimental_column
        )

        experimental_datasets.append(
            {
                "file": file_path,
                "wavelength": wl_exp,
                "reflectance": R_exp
            }
        )

    return experimental_datasets


def plot_two_models_with_experimental_data(
    wavelengths_nm,
    R_model_1_percent,
    R_model_2_percent,
    experimental_datasets,
    stack_model_1,
    stack_model_2,
    incident_angle_deg,
    model_1_label,
    model_2_label
):
    """
    Plot two TMM models and the experimental datasets on the same graph.
    """

    tio2_thickness_model_1_nm = stack_model_1[1]["thickness_nm"]
    tio2_thickness_model_2_nm = stack_model_2[1]["thickness_nm"]

    plt.figure(figsize=(9, 5))

    # -----------------------------------------------------
    # Plot TMM model 1
    # -----------------------------------------------------

    plt.plot(
        wavelengths_nm,
        R_model_1_percent,
        linewidth=2.2,
        label=(
            f"{model_1_label}. "
            f"Thickness = {tio2_thickness_model_1_nm:.0f} nm"
        )
    )

    # -----------------------------------------------------
    # Plot TMM model 2
    # -----------------------------------------------------

    plt.plot(
        wavelengths_nm,
        R_model_2_percent,
        linewidth=2.2,
        #linestyle="--",
        label=(
            f"{model_2_label}. "
            f"Thickness = {tio2_thickness_model_2_nm:.0f} nm"
        )
    )

    # -----------------------------------------------------
    # Plot experimental data
    # -----------------------------------------------------

    for dataset in experimental_datasets:
        plt.plot(
            dataset["wavelength"],
            dataset["reflectance"],
            linewidth=1.5,
            linestyle="--",
            label=f"Experimental data"
        )

    plt.xlabel("Wavelength (nm)")
    plt.ylabel("Reflectance (%)")

    plt.title(
        f"Reflectance comparison at {incident_angle_deg:.1f}°\n"
        f"Two TMM models with different TiO2 layer"
    )

    plt.grid(True, alpha=0.3)
    plt.legend()
    plt.tight_layout()
    plt.savefig('dense vs mesoporous.png', dpi=600)
    plt.show()


# =========================================================
# MAIN
# =========================================================

if __name__ == "__main__":

    # -----------------------------------------------------
    # Load experimental data only once
    # -----------------------------------------------------

    experimental_datasets = load_all_experimental_files(
        experimental_files,
        experimental_column
    )

    # -----------------------------------------------------
    # TMM MODEL 1
    # -----------------------------------------------------

    R_model_1 = compute_reflectance_spectrum(
        stack_model_1,
        wavelengths_nm,
        incident_angle_deg
    )

    R_model_1_percent = R_model_1 * 100

    # -----------------------------------------------------
    # TMM MODEL 2
    # -----------------------------------------------------

    R_model_2 = compute_reflectance_spectrum(
        stack_model_2,
        wavelengths_nm,
        incident_angle_deg
    )

    R_model_2_percent = R_model_2 * 100

    # -----------------------------------------------------
    # Plot both models and all experimental data together
    # -----------------------------------------------------

    plot_two_models_with_experimental_data(
        wavelengths_nm=wavelengths_nm,
        R_model_1_percent=R_model_1_percent,
        R_model_2_percent=R_model_2_percent,
        experimental_datasets=experimental_datasets,
        stack_model_1=stack_model_1,
        stack_model_2=stack_model_2,
        incident_angle_deg=incident_angle_deg,
        model_1_label=model_1_label,
        model_2_label=model_2_label
    )