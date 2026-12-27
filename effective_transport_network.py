import numpy as np 
import networkx as nx
import matplotlib.pyplot as plt 


def triangular_lattice (N, noise=0.0, seed=0):
    random = np.random.default_rng(seed)
    G = nx.Graph()
    for i in range (N):
        for j in range (N):
            neighbours = []
            if i + 1 < N:
                neighbours.append((i+1, j))
            if j + 1 < N: 
                neighbours.append((i, j+1))
            if i+1 < N and j+1 < N:
                neighbours.append((i+1, j+1))

            for nb in neighbours:
                R = 1 + random.uniform (-noise, noise)
                G.add_edge((i, j), nb, R = R)
    return G

def Laplacian (G):
    n = len (G)
    L = np.zeros((n, n))
    nodes = list(G.nodes)
    index = {node: k for k, node in enumerate(nodes)}
    for u, v, data in G.edges(data = True):
        a = index[u]
        b = index [v]
        resistance = data["R"]
        g = 1/resistance 
        L[a][a] += g
        L[b][b] += g
        L[a][b] = -g
        L[b][a] = -g
    return L 


def effective_resistance (L_dagger, G): 
    n = len (G) 
    nodes = list(G.nodes)
    index = {node: k for k, node in enumerate(nodes)}

    for u, v, data in G.edges(data = True):
        a = index[u]
        b = index [v]
        resistance = data["R"]
        R_eff = L_dagger[a][a] + L_dagger[b][b] - 2 * L_dagger[a][b]
        rho = resistance/R_eff - 1 
        data["rho"] = rho



def prune (G, T, restricted, seed=0):
    rng = np.random.default_rng(seed)

    dissipation = []
    fiedler = []
    H = G.copy()
    removed = []
    while True: 
        L = Laplacian(H)
        n = len (H)
        J = np.ones ((n, n))
        M = L + J/n
        L_dagger = np.array(np.linalg.inv(M)) - J/n
        effective_resistance(L_dagger, H)
        dissipation.append(n * np.trace(L_dagger))
        fiedler.append (np.linalg.eigvalsh(L)[1])
        rho_max = -1
        for u, v, data in H.edges(data = True):
            if data["rho"] > rho_max:
                rho_max = data["rho"]
                u_max = u 
                v_max = v 

        if rho_max <= 1: 
             break
        candidates = []
        if restricted:
            for u, v, data in H.edges(data = True):
                if data["rho"] > 1:
                    candidates.append ((u, v))
                
        else:
            bridges = list(nx.bridges(H))
            for u, v, data in H.edges(data = True):
                if (u, v) not in bridges and (v, u) not in bridges:
                    candidates.append((u, v))
            
        if T == 0:
            chosen = (u_max, v_max)
        else:
            rhos = np.array([H[u][v]["rho"] for u, v in candidates])
            weights = np.exp((rhos - rho_max)/T)  # exp of (rhos - rho_max) / T, using np.exp
            p = weights/sum(weights)            # weights divided by their sum
            k = rng.choice(len(candidates), p=p)
            chosen = candidates[k]
        # takes the edge out of the graph
        H.remove_edge(*chosen)
        # writes down which edge you took out
        removed.append(chosen)
        
    return H, dissipation, fiedler, removed

cases = [(0, True)] + [(T, r) for T in (0.25, 1, 4, np.inf) for r in (True, False)]
final_edge_counts = {case: [] for case in cases}
#stores how many edges are left when each pruning run stops
whole_dissipation_history = {case: [] for case in cases}
#entry number for d in case = number of edges removed 
N = 12
for case in cases:
    T, restricted = case 
    for seeds in range (50):
        lattice = triangular_lattice(N, noise = 0.3, seed = seeds)
        H, d, fiedler, removed = prune (lattice, T, restricted, seed= seeds)
        whole_dissipation_history[case].append(d)
        final_edge_counts[case].append(H.number_of_edges())    

#mean = typical number of edges left
#standard deviation = how much final_edge_counts vary from network to network 
for case in cases:
    counts = final_edge_counts[case]
    print(case, np.mean(counts), np.std(counts, ddof = 1))

#largest final edge count over all cases and seeds (all 150 runs)
m_star = max (max(final_edge_counts[case]) for case in cases)
#every run has m_star number of edges at some point

for case in cases:
    values = []
    for d in whole_dissipation_history[case]:
        values.append(d[385 - m_star])
        #dissipation after k removals
        #no. of edges removed k = 385 - m_star
    print(case, m_star, np.mean(values), np.std(values, ddof =1))
    #mean dissipation over 50 runs, and corresponding sd



labels = ["0", "1/4", "1", "4", "∞"]
x = range(len(labels))

fig, axes = plt.subplots(1, 3, figsize=(15, 4))

for restricted, name in [(True, "restricted"), (False, "paper's rule")]:
    # T = 0 is the same for both rules
    keys = [(0, True)] + [(T, restricted) for T in (0.25, 1, 4, np.inf)]
    #final number of edges, one value per seed, for each T
    edges = [final_edge_counts[c] for c in keys]
    #dissipation of the finished network (last entry of each history)
    E_final = [[d[-1] for d in whole_dissipation_history[c]] for c in keys]
    #dissipation when every network has m* edges (385 - m* removals)
    E_equal = [[d[385 - m_star] for d in whole_dissipation_history[c]] for c in keys]
    #one panel for each of the three quantities 
    for ax, data in zip(axes, [edges, E_final, E_equal]):
        # data rows are T values, columns are seeds; axis=1 averages over seeds
        # point = mean, error bar = sample standard deviation (ddof=1)
        ax.errorbar(x, np.mean(data, axis=1), np.std(data, axis=1, ddof=1),
                    marker="o", capsize=3, label=name)

titles = ["Final edge count", "Final dissipation", f"Dissipation at {m_star} edges"]
for ax, title in zip(axes, titles):
    ax.set_xticks(x, labels)
    ax.set_xlabel("T")
    ax.set_title(title)
    ax.legend()

axes[1].set_yscale("log")
plt.tight_layout()
plt.savefig("dissipation_vs_T.png", dpi=200)
plt.show()