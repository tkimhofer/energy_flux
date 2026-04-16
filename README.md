# energy_flux

An ODE-based modelling approach to (muscular) energy metabolism.

## Overview

This project implements a mechanistic model of cellular energy metabolism with a focus on glycolysis and downstream 
lactate production. The system is described using ordinary differential equations (ODEs), enabling simulation of 
metabolite dynamics under varying physiological and parameter conditions.

The model follows the flow of energy substrates from extracellular glucose uptake to intracellular processing and 
eventual conversion into lactate.

## Conceptual Model

The model represents a simplified, steady-state approximation of muscular metabolism:

1. **Glucose uptake**  
   Glucose is imported from an extracellular compartment (e.g. blood) into the cell, modelled via saturable transport kinetics (GLUT4).

2. **Glycolytic processing**  
   Intracellular glucose is metabolised through glycolysis, incorporating key regulatory steps (e.g. HK, PFK-1).

3. **Energy turnover**  
   ATP production is coupled to glycolytic flux and NAD/NADH redox system.

4. **Lactate formation**  
   End products of glycolysis are converted to lactate, representing anaerobic energy metabolism.

## Modelling Approach

- **ODE-based system**:  
  Each metabolite pool is represented as a state variable with time-dependent dynamics.

- **Flux-driven formulation**:  
  Reaction rates (fluxes) define the system behaviour and are modelled using kinetic laws (e.g. Michaelis–Menten, allosteric regulation).

- **Steady-state perspective**:  
  While dynamic, the model is designed to explore quasi steady-state regimes and system responses to perturbations.

## Goals

- Explore how parameter changes affect metabolic fluxes and metabolite concentrations  
- Investigate sensitivity of regulatory steps (e.g. feedback inhibition)  
- Provide a transparent and extensible framework for hypothesis testing in energy metabolism  

## Future Directions

- Parameter estimation and optimisation against experimental data
- Bayesian formulation using parameter distributions instead of fixed point estimates
- Aerobic / TCA cycle and system-level extension (e.g. mitochondria, Cori cycle)  
- Integration with experimental metabolomics data  

## Scope

This is a conceptual and computational model, not intended as a fully validated physiological representation. The focus is on interpretability, flexibility, and exploration of system behaviour.

---