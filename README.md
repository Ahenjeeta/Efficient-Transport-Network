# Edge pruning by relative resistance

An independent Python implementation inspired by Le Verge-Serandour et al.,
*Efficient Transport Networks through Edge Pruning by Relative Resistance*
(arXiv:2610.13582, 2026). It is not the authors' code.

## Method
Each edge has a relative resistance ρ = R / R_eff − 1. Edges are removed one
at a time until every remaining edge has ρ ≤ 1. An edge is chosen with
probability proportional to exp[(ρ − ρ_max) / T]. T = 0 removes the edge with
the largest ρ, and T = ∞ chooses uniformly.

## Setup
- 12 × 12 triangular lattice (144 nodes, 385 edges)
- Edge resistances drawn uniformly from 1 ± 0.3
- T = 0, 1/4, 1, 4 and ∞
- 50 random seeds per setting

## Differences from the paper
- **Extra pruning rule:** besides choosing among all edges that do not
  disconnect the network (as in the paper's supplement), I also test choosing
  only among superfluous edges (ρ > 1).
- **Lattice:** I use a 12 × 12 lattice, while the paper's lattice figures use
  5 or 6 layers. Absolute values are therefore not directly comparable.
- **Computing ρ:** I use the pseudo-inverse of the graph Laplacian instead of
  Kron reduction.
- **Comparison:** total dissipation is reported for the final networks and also
  at a common edge count, since each rule stops at a different number of edges.

## Measurements
- Number of edges in the final network
- Total dissipation, E = n Tr(L†)

## Planned
- Mean cycle length
- Degree distribution

## Run
    pip install numpy networkx matplotlib
    python effective_transport_network.py


Restricting Boltzmann pruning to superfluous edges (ρ > 1) greatly reduces its sensitivity to T: at equal edge count, random pruning dissipates about 12% more than maximum pruning, compared with about 55% for the unrestricted rule.
