# Edge pruning by relative resistance

An independent Python implementation inspired by Le Verge-Serandour et al.,
*Efficient Transport Networks through Edge Pruning by Relative Resistance*
(arXiv:2610.13582, 2026). It is not the authors' code.

## Method

Each edge has a relative resistance ρ = R / R_eff − 1. Edges are removed one
at a time until every remaining edge has ρ ≤ 1. An edge is chosen with
probability proportional to exp[(ρ − ρ_max) / T]. T = 0 removes the edge with
the largest ρ, and T = ∞ chooses uniformly among the candidate edges.

**Two readings of the pruning rule:** the main text of the paper describes
removing superfluous edges (ρ > 1), while the supplement draws from all edges
and rejects those that would disconnect the network. I implement and compare
both.

## Results

Restricting Boltzmann pruning to superfluous edges greatly reduces its
sensitivity to T. Comparing T = ∞ with T = 0 at the same edge count (238),
averaged over 50 seeds, random pruning dissipates about **12% more** than
maximum pruning with the restricted rule, and about **55% more** with the
unrestricted rule.

![Final edge count and dissipation for each T](dissipation_vs_T.png)

In the plot, "restricted" means only edges with ρ > 1 can be removed, and
"paper's rule" means any edge can be removed if the network stays connected
(the supplement's version).

## Setup

- 12 × 12 triangular lattice (144 nodes, 385 edges)
- Edge resistances drawn uniformly from 1 ± 0.3
- T = 0, 1/4, 1, 4 and ∞
- 50 random seeds per setting

## Measurements

- Number of edges in the final network
- Total dissipation, E = n Tr(L†), for the final networks and at a common edge
  count, since each rule stops at a different number of edges

## Differences from the paper

- **Lattice:** I use a 12 × 12 lattice, while the paper's lattice figures use
  5 or 6 layers. Absolute values are therefore not directly comparable.
- **Resistance noise:** I use a uniform distribution, while the supplement
  mentions a Gaussian one.
- **Computing ρ:** I use the pseudo-inverse of the graph Laplacian instead of
  Kron reduction.

## Planned

- Mean cycle length
- Degree distribution

## Run

```
pip install numpy networkx matplotlib
python effective_transport_network.py
```

The full run takes a few minutes.
