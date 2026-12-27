# Effective-Transport-Network-
Pruning noisy triangular resistor networks by relative resistance, comparing maximum, Boltzmann and random edge removal by their effect on total dissipation.
This project explores how transport networks become sparser and more efficient when edges are pruned by their relative resistance. Starting from a triangular lattice with noisy resistances, edges are removed one at a time until none has ρ > 1. A temperature T controls the randomness, from always removing the largest ρ (T = 0) to choosing uniformly (T = ∞).

It also tests a variation: restricting random choices to superfluous edges (ρ > 1) instead of any edge whose removal keeps the network connected.

Based on Le Verge-Serandour et al., Efficient Transport Networks through Edge Pruning by Relative Resistance (arXiv:2610.13582, 2026). This is an independent implementation, not the authors' code.
