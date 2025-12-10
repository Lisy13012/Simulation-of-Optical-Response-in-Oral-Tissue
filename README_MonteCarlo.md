# Monte Carlo Light Propagation Simulations

This repository contains two MATLAB scripts designed to simulate light
propagation in multilayer biological tissue using **MCmatlab**:

------------------------------------------------------------------------

## 1. `Code_keratin_nokeratin`

### Purpose

Simulates optical behavior (fluence, reflectance, absorbance) in a
**5‑layer oral mucosa model** **without blood vessels**.\
Two wavelengths (415 nm and 450 nm) and two epithelial conditions are
considered: - **Keratinized** - **Non‑keratinized**

### Key Features

-   Generates fluence‑vs‑depth curves with shaded anatomical layers.\
-   Computes reflectance and absorbance for each configuration.\
-   Saves figures automatically in `Simulation_Results/`.\
-   Uses custom geometry and wavelength‑dependent optical properties
    through:
    -   `geometryDefinition_no_vessel`
    -   `mediaPropertiesFunc`

### Outputs

-   Fluence profile figure\
-   Reflectance plot\
-   Absorbance plot\
-   All results stored in `Simulation_Results/`

------------------------------------------------------------------------

## 2. `Code_playing_with_blood_depth`

### Purpose

Studies the **effect of small blood vessels** located at varying depths
(200--900 μm) on light reflectance and fluence.\
Simulates 4 main cases: - 415 nm --- keratinized / non‑keratinized\
- 450 nm --- keratinized / non‑keratinized

### Key Features

-   Two‑step simulation:
    1.  **Control simulations** without blood vessels\
    2.  **Vessel‑inclusion simulations** for each depth\
-   Blood vessels modeled as small horizontal cylinders using:
    -   `geometryDefinition_small_vessels`
    -   `mediaPropertiesFunc_local`
-   Saves geometry visualizations for each case.\
-   Stores reflectance, absorbance, and depth fluence profiles.

### Outputs

-   Geometry figures (control and vessel cases)\
-   Reflectance vs vessel depth\
-   Absorbance vs vessel depth\
-   Fluence profiles\
    All stored in `Simulation_Results/`.

------------------------------------------------------------------------

## Requirements

-   MATLAB\
-   **MCmatlab** toolbox\
-   Sufficient CPU threads for parallel simulation\
-   Write permissions to create the output folder

------------------------------------------------------------------------

## Folder Structure

    Simulation_Results/
        ├── Geometry_Control_*.png
        ├── Geometry_Vessels_*.png
        ├── Fluence_*.png
        ├── Reflectance_*.png
        ├── Absorbance_*.png

------------------------------------------------------------------------

## Usage

Simply run each script in MATLAB:

``` matlab
run('Code_keratin_nokeratin.m')
run('Code_playing_with_blood_depth.m')
```

Results will automatically be generated and saved.

------------------------------------------------------------------------

## Notes

-   The model assumes homogeneous scattering/absorption inside each
    anatomical layer.\
-   Optical coefficients vary with wavelength and keratinization state.\
-   Vessel simulations assume uniform vessel radius and optical
    properties.

------------------------------------------------------------------------

If you need help integrating these into a larger project, generating
plots, or writing a report section, feel free to ask!
