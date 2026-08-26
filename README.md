# Experimental certification of the Nonlocal Advantages of Quantum Imaginarity
Matlab project relevant to the work reported in the preprint ["Experimental certification of the Nonlocal Advantages of Quantum Imaginarity"]()

# 1. For the Appendix A
The Matlab function [`compute_NAQI.m`](compute_NAQI.m) computes the quantum parameter for the NAQI criterion for an arbitrary two‑qubit state $\rho_{AB}$.

The project [`MainProject1.m`](MainProject1.m) generates a theoretical figure, in which the red line corresponds to the violation parameter $\Delta_{\mathrm{QI}}$ for $\rho_{\mathrm{B}}(p)$ with varying mixture parameter $p \in [0,1]$, and the dots represent our experimental choices. After the operation is completed, the optimal angles for the experimental dots are stored as rows in the variable `Experiment_x`. More precisely, the i‑th row `Experiment_x(i,:)` contains the optimal angle parameters $\lbrace \theta_1,\phi_1,\theta_2,\phi_2,\theta_3,\phi_3,\theta_4,\phi_4\rbrace$ (in radians) for the i‑th dot.

The project [`MainProject2.m`](MainProject2.m) generates a theoretical figure for $\rho_{\mathrm{W}}(p)$, which is analogous to `MainProject1`.

It is worth noting that, due to the existence of multiple optimal solutions, the results obtained by running the program may differ from those given in the paper, yet they can all achieve optimal outcomes.

# 2. For the Appendix B 
The project [`benchmark_sqp_vs_gasqp.m`](benchmark_sqp_vs_gasqp.m) compare the hybrid GA-SQP algorithm against the standard SQP algorithm. Upon execution, it produces the result file "sqp_vs_gasqp_results.mat" and simultaneously logs the same data in CSV format as "sqp_vs_gasqp_results.csv". The recorded metrics include the optimal objective values and the corresponding runtime for each method.

The Mathematica notebook [`NAQI_Maximize_integrated.nb`](NAQI_Maximize_integrated.nb) employs the built‑in Maximize and NMaximize solvers to obtain optimal values. It generates the output file "NAQI_Maximize_NMaximize_benchmark.csv", which also contains the optimal values and runtime measurements.

It is worth noting that the GA settings are not identical between [`benchmark_sqp_vs_gasqp.m`](benchmark_sqp_vs_gasqp.m) and [`compute_NAQI.m`](compute_NAQI.m). Specifically, [`compute_NAQI.m`](compute_NAQI.m) aimed at maximizing the objective function as much as possible, whereas [`benchmark_sqp_vs_gasqp.m`](benchmark_sqp_vs_gasqp.m) adopts a different configuration to maintain an equitable benchmark between the SQP and GA‑SQP algorithms.

## Dependencies
- MATLAB (tested on R2022b)
- Mathematica 12.0
