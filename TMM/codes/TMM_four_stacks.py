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

# Y-axis limits
y_min = 0
y_max = 90

# Output image
output_figure = "Annealed_reference_300nm.png"

# =========================================================
# STACK THICKNESS PARAMETERS
# =========================================================
# Enter the film1 and film2 thicknesses for the four models.
# Each pair is written as:
# (film1 thickness in nm, film2 thickness in nm)

stack_thicknesses = [
    (300.0, 15.0),    # Model 2
]

# =========================================================
# EXPERIMENTAL DATA FILE
# =========================================================

experimental_file = "tio2_incident_Y.txt"

# Column 0 = wavelength
# Column 1 = first reflectance dataset
experimental_column = 2

# =========================================================
# MATERIAL FILES AND FIXED LAYERS
# =========================================================

film1_csv = (
    ".venv/Lib/site-packages/tmm_fast/materials/"
    "Anatase_interpolated.txt"
)

film2_csv = (
    ".venv/Lib/site-packages/tmm_fast/materials/"
    "TiN_interpolated.txt"
)

film3_thickness_nm = 15.0
film3_csv = (
    ".venv/Lib/site-packages/tmm_fast/materials/"
    "Ti_P.B. Johnson.txt"
)

substrate_csv = (
    ".venv/Lib/site-packages/tmm_fast/materials/"
    "Si_D.Franta.txt"
)

# =========================================================
# FUNCTIONS
# =========================================================

def create_stack(film1_thickness_nm, film2_thickness_nm):
    """Create one optical stack using the selected film thicknesses."""

    return [
        {
            "name": "air",
            "thickness_nm": np.inf,
            "csv": None,
            "n_const": 1.0 + 0.0j,
        },
        {
            "name": "film1",
            "thickness_nm": film1_thickness_nm,
            "csv": film1_csv,
            "n_const": None,
        },
        {
            "name": "film2",
            "thickness_nm": film2_thickness_nm,
            "csv": film2_csv,
            "n_const": None,
        },
        {
            "name": "film3",
            "thickness_nm": film3_thickness_nm,
            "csv": film3_csv,
            "n_const": None,
        },
        {
            "name": "substrate",
            "thickness_nm": np.inf,
            "csv": substrate_csv,
            "n_const": None,
        },
    ]


def load_nk_function(file_path):
    """Load wavelength-dependent n and k values from a text file."""

    df = pd.read_csv(
        file_path,
        sep=r"\s+",
        header=None,
        engine="python",
    )

    wl = df.iloc[:, 0].values.astype(float)
    n = df.iloc[:, 1].values.astype(float)
    k = df.iloc[:, 2].values.astype(float)

    f_n = interp1d(
        wl,
        n,
        kind="linear",
        bounds_error=False,
        fill_value="extrapolate",
    )

    f_k = interp1d(
        wl,
        k,
        kind="linear",
        bounds_error=False,
        fill_value="extrapolate",
    )

    return lambda wavelength_nm: (
        f_n(wavelength_nm) + 1j * f_k(wavelength_nm)
    )


def build_material_functions(stack):
    """Build one refractive-index function for each stack layer."""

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
    incident_angle_deg,
):
    """Calculate the unpolarized reflectance spectrum of one stack."""

    theta_rad = np.radians(incident_angle_deg)
    d_list = [layer["thickness_nm"] for layer in stack]
    nk_functions = build_material_functions(stack)

    reflectance = np.zeros_like(wavelengths_nm, dtype=float)

    for i, wavelength_nm in enumerate(wavelengths_nm):
        n_list = [
            refractive_index(wavelength_nm)
            for refractive_index in nk_functions
        ]

        result = unpolarized_RT(
            n_list,
            d_list,
            theta_rad,
            wavelength_nm,
        )

        reflectance[i] = result["R"]

    return reflectance


def load_experimental_data(file_path, column_index=1):
    """Load wavelength and reflectance data from the experimental file."""

    df = pd.read_csv(
        file_path,
        sep=r"\s+",
        engine="python",
    )

    wavelength_exp = df.iloc[:, 0].values.astype(float)
    reflectance_exp = df.iloc[:, column_index].values.astype(float)

    return wavelength_exp, reflectance_exp


# =========================================================
# MAIN
# =========================================================

if __name__ == "__main__":

    # Load experimental data once
    wl_exp, R_exp = load_experimental_data(
        experimental_file,
        experimental_column,
    )

    plt.figure(figsize=(10, 6))

    plt.plot(
        wl_exp,
        R_exp,
        linewidth=1.8,
        linestyle="--",
        color="green",
        label="Experimental data",
    )

    # Plot all four TMM models
    for model_number, (
        film1_thickness_nm,
        film2_thickness_nm,
    ) in enumerate(stack_thicknesses, start=1):

        stack = create_stack(
            film1_thickness_nm,
            film2_thickness_nm,
        )

        R_model = compute_reflectance_spectrum(
            stack,
            wavelengths_nm,
            incident_angle_deg,
        )

        R_model_percent = R_model * 100

        total_tio2_thickness_nm = (
            film1_thickness_nm + film2_thickness_nm
        )

        plt.plot(
            wavelengths_nm,
            R_model_percent,
            linewidth=2,
            label=(
                f"Model {model_number}: "
                f"Annealed 300 nm reference = {film1_thickness_nm:.0f} nm, "
                #f"Compact anatase = {film2_thickness_nm:.0f} nm "
                #f"(total = {total_tio2_thickness_nm:.0f} nm)"
            ),
        )

    # Plot the experimental data

    plt.xlabel("Wavelength (nm)", fontsize=16)
    plt.ylabel("Reflectance (%)", fontsize=16)

    plt.title(
        f"Reflectance comparison at {incident_angle_deg:.1f}°",
        fontsize=17,
        pad=12,
    )

    plt.tick_params(
        axis="both",
        which="major",
        labelsize=14,
    )

    plt.grid(True, alpha=0.3)
    plt.legend(fontsize=12)
    plt.ylim(y_min, y_max)

    plt.tight_layout()
    plt.savefig(
        output_figure,
        dpi=600,
        bbox_inches="tight",
    )
    plt.show()
