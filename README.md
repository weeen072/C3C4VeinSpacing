# C3C4VeinSpacing

**Quantitative modeling of SHR–SCR and auxin balance in C3 and C4 leaf vein patterning**

This repository contains the simulation code used in the study:

> **Quantitative modeling reveals SHR–SCR and auxin balance as a regulatory axis for C3 and C4 leaf vein patterning**  
> Wentao Dong, Tiangen Chang, Peng Wang, Nan Yu, Ertao Wang  
> *Science China Life Sciences* (under revision)

The code implements a mechanistic, cell-based reaction–diffusion model that simulates early leaf vein patterning in C3 and C4 plants. The framework integrates SHR–SCR signaling, auxin dynamics, and nutrient-dependent growth constraints to reproduce experimentally observed differences in interveinal spacing between C3 rice and C4 maize.

---

## Conceptual overview

<p align="center">
  <img src="./images/Fig1.jpg" width = "1000" alt="method" align=center />
</p>

The model represents a transverse one-dimensional cellular file spanning the region between two adjacent veins at the P3/P4 leaf primordium stage. Each cell is characterized by:

- Molecular concentrations: SHR, SCR, SHR–SCR complex, auxin, and nutrient substrate  
- Cell volume and growth state  
- Cell fate (ground tissue or procambial/vascular)

Developmental patterning emerges from the interaction between:

- Non-cell-autonomous SHR transport and SHR–SCR complex formation  
- Antagonistic regulation between SHR–SCR activity and auxin  
- Nutrient-dependent constraints on cell growth and differentiation  
- Threshold-based procambial (vein) initiation  

The model is intentionally compact and mechanistic. Its purpose is to test whether **quantitative balance between conserved antagonistic pathways** is sufficient to generate stable C3-like or C4-like vein-spacing regimes.


---

## Model features

- Reaction–diffusion framework for SHR, auxin, and nutrient substrate  
- Michaelis–Menten kinetics for SHR–SCR complex formation  
- Effective synthesis/activity multipliers for SHR, SCR, and auxin  
- Cell growth and symmetric division constrained by nutrient availability  
- Auxin-threshold–based procambial (vein) initiation  


The model does **not** attempt to simulate full leaf morphogenesis or photosynthetic metabolism. It focuses on early developmental patterning logic underlying interveinal spacing.

---

## Requirements

The code is written in Python and requires standard scientific computing libraries:

- Python ≥ 3.8  
- NumPy  

No specialized or proprietary dependencies are required.

---

## Running the simulations

The main simulation can be executed from the command line:

```bash
python leafDevSimulator.py SHR_coef SCR_coef auxin_coef cond_SHR_coef km_SC_C_coef
```

### Key parameters

The three command-line arguments control **effective synthesis/activity multipliers**:

- `SHR_coef` – SHR synthesis/activity multiplier  
- `SCR_coef` – SCR synthesis/activity multiplier  
- `auxin_coef` – auxin synthesis/activity multiplier  

These parameters are **dimensionless effective scalars** and do not represent absolute protein concentrations or direct transcript-to-protein conversion.

---

## Default model settings

- **C3 (rice-like) baseline**
  ```
  SHR_coef   = 1
  SCR_coef   = 1
  auxin_coef = 1
  ```

- **C4 (maize-like) baseline**
  ```
  SHR_coef   = 2
  SCR_coef   = 2
  auxin_coef = 5
  ```

These values are guided by comparative transcriptomic trends reported in the literature and are used as biologically informed priors rather than uniquely fitted parameters.

---

## Output and analysis

The simulation records:

- Mean number of mesophyll cells separating adjacent veins (primary vein-spacing metric)  
- Total cell number at the end of simulation (used as a growth proxy)  
- Time evolution of molecular concentrations 

These outputs were used to generate all figures in the main text and Supplementary Information, including sensitivity analyses and two-parameter regime maps.

---

## Robustness and sensitivity analyses

To assess robustness, the study includes:

- One-factor sensitivity analyses for:
  - SHR transport conductance  
  - SHR–SCR interaction strength  
  - SHR, SCR, and auxin synthesis multipliers  

- Proxy simulations approximating expanded SHR expression domains  

- Two-parameter sweeps across SHR–SCR activity and auxin synthesis strength  

These analyses demonstrate that qualitative C3-like versus C4-like vein-spacing regimes are governed by the **balance between SHR–SCR activity and auxin**, rather than by a narrow or fragile parameter choice.

---

## Scope and limitations

This model formalizes a mechanistic hypothesis for early leaf vein patterning. It does not:

- Explicitly model PIN polarity dynamics or detailed sugar-signaling pathways  
- Enumerate all regulators involved in leaf development  
- Establish biological causality on its own  

Instead, it provides a quantitative framework consistent with published perturbation data and generates falsifiable predictions for future experimental testing.

---

## Citation

If you use this code, please cite:

Dong, W., Chang, T., Wang, P., Yu, N., & Wang, E.  
**Quantitative modeling reveals SHR–SCR and auxin balance as a regulatory axis for C3 and C4 leaf vein patterning.**  
*Science China Life Sciences* (under revision).

---

## Contact

For questions or comments, please contact:

- **Dr. Wentao Dong**: dongwentao@njau.edu.cn  
- **Dr. Tiangen Chang**: changtiangen@gmail.com
