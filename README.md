# COSMOS - COmmunity and Single Microbe Optimization System

[![Paper](https://img.shields.io/badge/npj_Systems_Biology_and_Applications-10.1038%2Fs41540--025--00534--w-2ea44f)](https://doi.org/10.1038/s41540-025-00534-w) [![Project page](https://img.shields.io/badge/Project_page-ramanlab.github.io-ee2128)](https://ramanlab.github.io/software/cosmos/) [![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

COSMOS provides a computational framework for comparing **monocultures** and **co-cultures** in identical environments to identify the optimal microbial system. The analysis spans diverse environments, exploring factors such as **medium composition**, **community interactions**, and **carbon sources**.

---

## Key Scripts  
- **Masterscripts for Four Environments (effect of medium composition and oxygen availability):**
  - `aerobicRich.m`  
  - `aerobicMinimal.m`  
  - `anaerobicRich.m`  
  - `anaerobicMinimal.m`
  
   Initial inputs like models and parameters (environment and kinetic) can be changed by manipulating these files.

- **Effect of Carbon Source:**  
  `CSanalysis.m`  

  Masterscript for carbon source analysis in aerobic rich environment. Change the parameters for other environments as found in the above masterscripts.
  
- **dynamic Flux Balance Analysis (dFBA):**  
  `dFBACom.m`
  
- **Effect of Interactions:**  
  `InteractionAnalysis.m`  

- **Productivity Comparison:**  
  `ProductivityAnalysis.m`  

- **Yield Comparison:**  
  `YieldAnalysis.m`
  
  All the results in the paper are based on productivity comparison. Alternatively one can use yield comparison if required.

- **Biomass Ratio Optimization:**  
  `optBiomassRatio.m`  

- **Experimental Validation:**  
  `validation_SoKp.m`
  
  To validate the algorithm by comparison with the experiments in https://doi.org/10.1186/s13068-023-02304-4

- **Collating data from all four environments for statistical analysis:**  
  `StatDataAnalysis.m` and `CS_StatDataAnalysis.m`
---

## Models Used  
All models were obtained from the **BiGG Models** and **BioModels** databases. Some annotations were adjusted to ensure consistent formatting across the dataset.

---

## Prerequisites  
- **MATLAB**
- **COBRA Toolbox**  
- **IBM ILOG CPLEX**

All simulations were conducted using **MATLAB R2018a**, **COBRA Toolbox v3.0**, and **IBM ILOG CPLEX 12.8**.

Please initialise the COBRA Toolbox and the solver before running COSMOS
We recommend the ibm_cplex solver as COSMOS uses *fastFVA* for efficiency.

---

## How to Use  
1. Clone the repository:  
   ```bash
   git clone https://github.com/RamanLab/COSMOS.git

## Citation

If you use COSMOS in your work, please cite:

> Lavanya Raajaraam, Karthik Raman (2025). COSMOS: COmmunity and Single Microbe Optimisation System. *npj Systems Biology and Applications* **11**:51. [doi:10.1038/s41540-025-00534-w](https://doi.org/10.1038/s41540-025-00534-w)

```bibtex
@article{Raajaraam2025COSMOS,
  author  = {Lavanya Raajaraam and Karthik Raman},
  title   = {COSMOS: COmmunity and Single Microbe Optimisation System},
  journal = {npj Systems Biology and Applications},
  year    = {2025},
  volume  = {11},
  pages   = {51},
  doi     = {10.1038/s41540-025-00534-w}
}
```

## Learn more

- **Project page:** [ramanlab.github.io/software/cosmos](https://ramanlab.github.io/software/cosmos/): an overview, how others have used it, and related publications
- **Lab:** [Computational Systems Biology Lab, IIT Madras](https://ramanlab.github.io/)

## License

Released under the [MIT License](LICENSE).
