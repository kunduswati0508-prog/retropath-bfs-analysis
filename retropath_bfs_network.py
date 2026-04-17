import csv
from collections import deque, defaultdict
import networkx as nx
import matplotlib.pyplot as plt
from networkx.drawing.nx_pydot import graphviz_layout

RESULTS_FILE = "results__2_.csv"

# ======================================================
# COFACTOR PRUNING 
# ======================================================
cofactors = {
    "Water",
    "Oxygen",
    "NADPH",
    "cytidine diphosphate",
    "cytidine triphosphate",
    "diphosphoric acid",
    "phosphoric acid",
}

# ======================================================
# LOAD CSV
# ======================================================
rows = []

with open(RESULTS_FILE, newline="", encoding="utf-8") as fh:
    reader = csv.DictReader(fh)
    for row in reader:
        rows.append(row)

print("[INFO] Loaded", len(rows), "reactions")

# ======================================================
# SOURCE NODE
# ======================================================
source = None

for r in rows:
    if r["Iteration"] == "0":
        source = r["Substrate InChI"].strip()
        break

print("[INFO] Source =", source)

# ======================================================
# BUILDING GRAPH
# ======================================================
graph = defaultdict(list)
edge_ec = {}
sink_nodes = set()

for r in rows:

    sub = r["Substrate InChI"].strip()
    prod = r["Product InChI"].strip()
    ec = r["EC number"].strip()

    if sub in cofactors or prod in cofactors:
        continue

    graph[sub].append(prod)
    edge_ec[(sub, prod)] = ec

    if r["In Sink"] == "1":
        sink_nodes.add(prod)

# ======================================================
# BFS FUNCTION
# ======================================================
def bfs(graph, start, target):

    q = deque([(start, [start])])
    visited = {start}

    while q:

        node, path = q.popleft()

        for nb in graph.get(node, []):

            if nb in visited:
                continue

            new_path = path + [nb]

            if nb == target:
                return new_path

            visited.add(nb)
            q.append((nb, new_path))

    return None

# ======================================================
# NETWORKX GRAPH
# ======================================================
G = nx.DiGraph()

for u in graph:
    for v in graph[u]:
        G.add_edge(u, v)

# ======================================================
# LABELLING OF GRAPH
# ======================================================
labels = {}

special = {
    source: "Lycopene",
    "isopentenyl pyrophosphate": "IPP",
    "dimethylallyl pyrophosphate": "DMAPP",
    "(2E)-geranyl diphosphate": "GPP",
    "farnesylpyrophosphoric acid": "FPP",
}

for n in G.nodes():
    if n in special:
        labels[n] = special[n]

k = 1
for n in G.nodes():
    if n not in labels:
        labels[n] = f"Int{k}"
        k += 1

# ======================================================
# PRINTING RESULTS
# ======================================================
print("\n==========================")
print("SHORTEST PATHS")
print("==========================")

for sink in sorted(sink_nodes):

    p = bfs(graph, source, sink)

    if p:
        print("\nTARGET:", labels.get(sink, sink))
        print("Steps:", len(p) - 1)

        for i, node in enumerate(p):
            print(" ", i, "->", labels.get(node, node))

# ======================================================
# PRINTING INTERMEDIATES
# ======================================================
print("\n==============================")
print("INTERMEDIATES (After Cofactor Pruning)")
print("==============================")

intermediates = []

for node in G.nodes():

    if node == source:
        continue

    if node in sink_nodes:
        continue

    intermediates.append(node)

for i, node in enumerate(sorted(intermediates), 1):
    print(i, ".", labels[node], "=", node)

# ======================================================
# COLOURING OF NODES
# ======================================================
colors = []

for n in G.nodes():

    if n == source:
        colors.append("green")

    elif n in sink_nodes:
        colors.append("red")

    else:
        colors.append("skyblue")

# ======================================================
# PLOTTING GRAPH
# ======================================================
plt.figure(figsize=(24,14))

pos = graphviz_layout(G, prog="dot")

nx.draw_networkx_nodes(
    G, pos,
    node_color=colors,
    node_size=2500
)

nx.draw_networkx_edges(
    G, pos,
    arrows=True,
    arrowstyle="-|>",
    arrowsize=30,
    width=2.3
)

nx.draw_networkx_labels(
    G, pos,
    labels,
    font_size=11,
    font_weight="bold"
)

# ======================================================
# LABELLING EDGES (EC NUMBERS)
# ======================================================
edge_labels = {}

for (u, v), ec in edge_ec.items():

    if (u, v) in G.edges():
        edge_labels[(u, v)] = ec.replace("[", "").replace("]", "")

nx.draw_networkx_edge_labels(
    G, pos,
    edge_labels=edge_labels,
    font_size=8,
    rotate=False,
    bbox=dict(facecolor="white", alpha=0.8)
)

plt.title("RetroPath BFS Network (Cofactors Removed)", fontsize=22)

plt.axis("off")
plt.tight_layout()
plt.show()
