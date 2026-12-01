# Photoelectrochemical Characterization of TiO₂ Nanostructures

**Master's Thesis | KU Leuven & imec | 2026**

![Python](https://img.shields.io/badge/Python-3776AB?logo=python&logoColor=white)
![Materials Science](https://img.shields.io/badge/Materials%20Science-TiO2-blue)
![Research](https://img.shields.io/badge/Research-Photoelectrochemistry-green)
![Optical Modelling](https://img.shields.io/badge/Optical%20Modelling-TMM-orange)

<p align="center">
  <img src="assets/graphical_abstract.png" width="90%">
</p>

## Project Overview

This repository contains my Master's thesis and the computational tools developed during my research at **imec**, as part of my MSc in Nanoscience, Nanotechnology and Nanoengineering at **KU Leuven**.

The research investigates the photoelectrochemical properties of mesoporous titanium dioxide (TiO₂) nanoscaffolds, with particular emphasis on the relationship between material morphology, crystallinity, surface chemistry and charge transport mechanisms.

Experimental characterization was combined with numerical modelling and scientific data analysis to investigate the physical and chemical mechanisms limiting photoelectrochemical performance.

**[Read the full Master's thesis](./Thesis_Samuel_final.pdf)**

## Research Objectives

- Investigate the photoelectrochemical response of mesoporous TiO₂ nanoscaffolds and compare it with dense TiO₂ thin films.
- Evaluate the influence of thermal treatments on crystallinity and charge transport.
- Investigate the effects of surface functionalization and electrolyte chemistry on photocurrent generation.
- Model the optical response of multilayer thin-film systems.
- Estimate theoretical photocurrent densities from incident photon flux and identify potential charge carrier losses.

## Experimental Methodology

| Technique | Purpose |
|---|---|
| Cyclic voltammetry (CV) | Investigation of electrochemical behaviour |
| Potentiostatic measurements | Photocurrent characterization |
| Open circuit potential (OCP) | Evaluation of photoelectrochemical potential |
| UV–Vis spectroscopy | Optical characterization of thin films |
| Raman spectroscopy | Crystalline phase identification |
| Scanning electron microscopy (SEM) | Morphological characterization |
| Transfer Matrix Method (TMM) | Optical modelling of multilayer structures |
| Photon flux analysis | Estimation of theoretical photocurrent |

## Computational Tools

### 1. Transfer Matrix Method (TMM)

**[Explore the TMM model](./Etalon_TMM)**

<p align="center">
  <img src="assets/thin-film and etalon.png" width="30%">
  <img src="assets/TMM_and_Experimental_data.png" width="30%">

</p>

Numerical modelling of the optical response of multilayer thin-film structures using the Transfer Matrix Method.

The model was developed to support the interpretation of experimental reflectance spectra and investigate the influence of material properties on optical interference.

Applications include:

- Simulation of wavelength-dependent reflectance.
- Modelling of multilayer optical systems.
- Analysis of thin-film interference fringes.
- Investigation of refractive index and layer thickness.
- Comparison between experimental and simulated optical spectra.

### 2. Photon Flux and Photocurrent Estimation

**[Explore the photon flux calculations](./photonflux)**

Computational analysis of the incident photon flux to estimate the theoretical photocurrent density under experimental illumination conditions.

The calculations provide a reference for evaluating measured photocurrents and investigating limitations associated with charge generation, transport and recombination.

Applications include:

- Spectral irradiance analysis.
- Wavelength-dependent photon flux calculations.
- Theoretical photocurrent density estimation.
- Comparison between theoretical and experimental performance.

## Key Findings

- Thermal treatment significantly improved the photoelectrochemical performance of mesoporous TiO₂ nanoscaffolds.
- Annealing at 500 °C induced crystallization into the anatase phase and resulted in an approximately fourteenfold increase in photocurrent compared with the as-formed nanoscaffold.
- Thermal treatment at lower temperatures improved the photoelectrochemical response without inducing crystallization.
- Charge transport limitations and carrier recombination were identified as important factors limiting the performance of amorphous mesoporous structures.
- Surface functionalization exhibited an electrolyte-dependent influence on photocurrent generation.

## Repository Structure

| File / Directory | Description |
|---|---|
| `Thesis_Samuel_final.pdf` | Complete Master's thesis |
| `Etalon_TMM/` | Transfer Matrix Method modelling |
| `Etalon_TMM/codes/` | Optical simulation code |
| `Etalon_TMM/Data/` | Optical modelling data |
| `photonflux/` | Photon flux and photocurrent analysis |
| `photonflux/code/` | Computational scripts |
| `photonflux/data/` | Input data for photon flux calculations |

## Technical Skills

**Materials Science**
- Semiconductor physics
- Thin-film materials
- Nanostructured materials
- Surface functionalization
- Structure–property relationships

**Experimental Characterization**
- Electrochemistry
- Photoelectrochemistry
- Optical spectroscopy
- Structural and morphological characterization

**Scientific Computing**
- Python
- Numerical modelling
- Scientific data processing
- Optical simulations
- Experimental data visualization

## Academic Information

**Author:** Samuel Ghezzi  
**Degree:** MSc in Nanoscience, Nanotechnology and Nanoengineering  
**Specialization:** Nanochemistry and Nanomaterials  
**University:** KU Leuven  
**Research Institution:** imec  
**Year:** 2026

## Citation

If you reference this work, please acknowledge the original Master's thesis and its author.

## Keywords

`TiO2` `Photoelectrochemistry` `Semiconductors` `Nanotechnology` `Thin Films` `Materials Science` `Charge Transport` `Optical Modelling` `Transfer Matrix Method` `Python` `Scientific Computing`
