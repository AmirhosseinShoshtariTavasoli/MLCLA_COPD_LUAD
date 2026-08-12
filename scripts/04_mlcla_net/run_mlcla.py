"""
Run MLCLA-Net community detection on the harmonized three-layer supra-network.

This implementation corresponds to the manuscript-described learning-automata
workflow:
  - one learning automaton per node-layer object;
  - candidate labels from the current label, intralayer neighbors, and
    same-identifier counterparts in other layers;
  - uniform action probabilities across the candidate actions available at
    iteration 0;
  - stochastic action sampling;
  - linear reward-penalty probability updates;
  - local intralayer and cross-layer agreement scoring;
  - global objective = mean intralayer modularity + lambda * interlayer
    same-identifier alignment;
  - best-observed partition retention with patience-based early stopping.

The final executable supra-network is unweighted. All input edge weights must
therefore equal 1.0.
"""

from __future__ import annotations

from pathlib import Path
import sys
sys.path.append(str(Path(__file__).resolve().parents[1]))

import argparse
from collections import defaultdict
import math

import networkx as nx
import numpy as np
import pandas as pd

from _utils import LOGGER, read_table, write_table


LAYER_PREFIX_TO_NAME = {
    "COPD_gene": "COPD_gene_coexpression",
    "miRNA_cross": "miRNA_associated_cross_regulatory",
    "LUAD_gene": "LUAD_gene_coexpression",
}
LAYER_NAMES = tuple(LAYER_PREFIX_TO_NAME.values())

PRIMARY_EXPECTED = {
    "total_node_layer_objects": 9546,
    "total_supra_network_edges": 187672,
    "genuine_three_layer_shared_genes": 150,
    "best_iteration": 92,
    "termination_iteration": 132,
    "best_global_objective": 0.5284,
    "average_intralayer_modularity": 0.5266,
    "interlayer_alignment": 0.0178,
    "COPD_gene_coexpression_modularity": 0.4093,
    "miRNA_associated_cross_regulatory_modularity": 0.4737,
    "LUAD_gene_coexpression_modularity": 0.6968,
}


def node_prefix(node: object) -> str:
    text = str(node).strip()
    if "::" not in text:
        raise ValueError(
            f"Node label does not follow LayerPrefix::BaseIdentifier format: {text!r}"
        )
    return text.split("::", 1)[0].strip()


def base_identifier(node: object) -> str:
    text = str(node).strip()
    if "::" not in text:
        raise ValueError(
            f"Node label does not follow LayerPrefix::BaseIdentifier format: {text!r}"
        )
    base = text.split("::", 1)[1].strip()
    if not base:
        raise ValueError(f"Empty base identifier in node label: {text!r}")
    return base


def layer_of(node: object) -> str:
    prefix = node_prefix(node)
    if prefix not in LAYER_PREFIX_TO_NAME:
        raise ValueError(
            f"Unknown layer prefix {prefix!r}. Expected one of "
            f"{sorted(LAYER_PREFIX_TO_NAME)}."
        )
    return LAYER_PREFIX_TO_NAME[prefix]


def load_supra_network(path: str):
    """
    Load the harmonized executable edge list.

    Required columns:
      source, target

    Optional:
      weight  (must equal 1.0 if present)
      layer
      edge_type
    """
    df = read_table(path).copy()
    if df.empty:
        raise ValueError("Supra-network edge table is empty.")

    lookup = {str(c).strip().lower(): c for c in df.columns}
    if "source" not in lookup or "target" not in lookup:
        raise ValueError(
            f"Supra-network requires source and target columns; found {list(df.columns)}"
        )

    source_col = lookup["source"]
    target_col = lookup["target"]

    if "weight" in lookup:
        weight_col = lookup["weight"]
        weights = pd.to_numeric(df[weight_col], errors="coerce")
        if weights.isna().any():
            raise ValueError("The weight column contains non-numeric values.")
        non_unit = ~np.isclose(weights.to_numpy(dtype=float), 1.0, atol=1e-12, rtol=0.0)
        if non_unit.any():
            examples = df.loc[non_unit, [source_col, target_col, weight_col]].head(10)
            raise ValueError(
                "The final MLCLA-Net topology is unweighted; all executable "
                "edge weights must equal 1.0. Example non-unit edges:\n"
                + examples.to_string(index=False)
            )
    else:
        df["weight"] = 1.0
        weight_col = "weight"

    full_graph = nx.Graph()
    layer_graphs = {layer: nx.Graph() for layer in LAYER_NAMES}
    node_layer: dict[str, str] = {}
    node_base: dict[str, str] = {}

    for _, row in df.iterrows():
        if pd.isna(row[source_col]) or pd.isna(row[target_col]):
            continue

        u = str(row[source_col]).strip()
        v = str(row[target_col]).strip()
        if not u or not v or u == v:
            continue

        lu, lv = layer_of(u), layer_of(v)
        bu, bv = base_identifier(u), base_identifier(v)

        for node, layer, base in ((u, lu, bu), (v, lv, bv)):
            previous_layer = node_layer.get(node)
            previous_base = node_base.get(node)
            if previous_layer is not None and previous_layer != layer:
                raise ValueError(f"Inconsistent layer assignment for node {node!r}.")
            if previous_base is not None and previous_base != base:
                raise ValueError(f"Inconsistent base identifier for node {node!r}.")
            node_layer[node] = layer
            node_base[node] = base
            full_graph.add_node(node, layer=layer, base_identifier=base)
            layer_graphs[layer].add_node(
                node, layer=layer, base_identifier=base
            )

        full_graph.add_edge(u, v, weight=1.0)

        if lu == lv:
            layer_graphs[lu].add_edge(u, v, weight=1.0)

    if full_graph.number_of_nodes() == 0:
        raise ValueError("No valid node-layer objects were loaded.")

    return df, full_graph, layer_graphs, node_layer, node_base


def build_base_identifier_index(node_base, node_layer):
    """
    base_identifier_index[identifier][layer] -> list of node-layer objects
    """
    index = defaultdict(lambda: defaultdict(list))
    for node, base in node_base.items():
        index[base][node_layer[node]].append(node)

    shared_all_three = sorted(
        base for base, layer_map in index.items()
        if all(layer in layer_map for layer in LAYER_NAMES)
    )
    return index, shared_all_three


def get_counterpart_nodes(node, node_base, node_layer, base_identifier_index):
    """
    Same-identifier node-layer objects represented in other layers.
    """
    base = node_base[node]
    own_layer = node_layer[node]
    counterparts = []
    for other_layer in LAYER_NAMES:
        if other_layer == own_layer:
            continue
        counterparts.extend(base_identifier_index[base].get(other_layer, []))
    return counterparts


def normalize_probabilities(probabilities):
    total = float(sum(probabilities.values()))
    if total <= 0:
        n = len(probabilities)
        if n == 0:
            raise ValueError("Cannot normalize an empty probability distribution.")
        return {action: 1.0 / n for action in probabilities}
    return {action: float(value) / total for action, value in probabilities.items()}


def weighted_choice(rng, probability_dict):
    actions = list(probability_dict)
    probs = np.array([probability_dict[a] for a in actions], dtype=float)
    probs = probs / probs.sum()
    return actions[int(rng.choice(len(actions), p=probs))]


def initialize_labels(full_graph, node_base, base_identifier_index):
    """
    Identifiers represented in >=2 layers receive a common base label.
    Single-layer identifiers receive a node-specific label.
    """
    labels = {}
    for node in full_graph.nodes():
        base = node_base[node]
        if len(base_identifier_index[base]) >= 2:
            labels[node] = f"BASE::{base}"
        else:
            labels[node] = f"NODE::{node}"
    return labels


def candidate_actions(
    node,
    labels,
    layer_graphs,
    node_layer,
    node_base,
    base_identifier_index,
):
    """
    Current label + intralayer-neighbor labels + same-identifier counterpart labels.
    """
    layer = node_layer[node]
    graph = layer_graphs[layer]
    actions = {labels[node]}

    if node in graph:
        for neighbor in graph.neighbors(node):
            actions.add(labels[neighbor])

    for counterpart in get_counterpart_nodes(
        node, node_base, node_layer, base_identifier_index
    ):
        actions.add(labels[counterpart])

    return sorted(actions)


def initialize_action_probabilities(
    full_graph,
    labels,
    layer_graphs,
    node_layer,
    node_base,
    base_identifier_index,
):
    """
    Uniform distribution across candidate actions available at iteration 0.
    """
    probabilities = {}
    for node in full_graph.nodes():
        actions = candidate_actions(
            node,
            labels,
            layer_graphs,
            node_layer,
            node_base,
            base_identifier_index,
        )
        p0 = 1.0 / len(actions)
        probabilities[node] = {action: p0 for action in actions}
    return probabilities


def local_score(
    node,
    proposed_label,
    labels,
    layer_graphs,
    node_layer,
    node_base,
    base_identifier_index,
    interlayer_lambda,
):
    """
    Intralayer neighborhood agreement + lambda * same-identifier agreement.
    """
    layer = node_layer[node]
    graph = layer_graphs[layer]

    intra_total = 0.0
    intra_same = 0.0
    if node in graph:
        for neighbor in graph.neighbors(node):
            weight = float(graph[node][neighbor].get("weight", 1.0))
            intra_total += weight
            if labels[neighbor] == proposed_label:
                intra_same += weight

    intra_score = intra_same / intra_total if intra_total > 0 else 0.0

    counterparts = get_counterpart_nodes(
        node, node_base, node_layer, base_identifier_index
    )
    if counterparts:
        inter_same = sum(
            1 for counterpart in counterparts
            if labels[counterpart] == proposed_label
        )
        inter_score = inter_same / len(counterparts)
    else:
        inter_score = 0.0

    return intra_score + interlayer_lambda * inter_score


def update_action_probabilities(
    probabilities,
    node,
    selected_action,
    actions,
    reward,
    reward_rate,
    penalty_rate,
):
    """
    Linear reward-penalty learning-automata update.
    """
    current = dict(probabilities.get(node, {}))

    for action in actions:
        if action not in current:
            current[action] = 1e-6

    current = normalize_probabilities(
        {action: current[action] for action in actions}
    )
    r = len(actions)

    if r == 1:
        probabilities[node] = {actions[0]: 1.0}
        return

    if reward:
        for action in actions:
            if action == selected_action:
                current[action] = (
                    current[action] + reward_rate * (1.0 - current[action])
                )
            else:
                current[action] = (1.0 - reward_rate) * current[action]
    else:
        for action in actions:
            if action == selected_action:
                current[action] = (1.0 - penalty_rate) * current[action]
            else:
                current[action] = (
                    penalty_rate / (r - 1)
                    + (1.0 - penalty_rate) * current[action]
                )

    probabilities[node] = normalize_probabilities(current)


def modularity_by_layer(layer_graphs, labels):
    """
    Modularity is calculated independently within each biological layer.
    """
    scores = {}
    for layer, graph in layer_graphs.items():
        if graph.number_of_nodes() == 0 or graph.number_of_edges() == 0:
            scores[layer] = 0.0
            continue

        community_map = defaultdict(set)
        for node in graph.nodes():
            community_map[labels[node]].add(node)

        communities = list(community_map.values())
        try:
            q = nx.algorithms.community.quality.modularity(
                graph, communities, weight="weight"
            )
        except Exception as exc:
            raise RuntimeError(
                f"Layer modularity failed for {layer}: {exc}"
            ) from exc

        scores[layer] = float(q)

    average = float(np.mean(list(scores.values()))) if scores else 0.0
    return average, scores


def interlayer_alignment_score(
    labels,
    base_identifier_index,
    shared_all_three,
):
    """
    Pairwise layer alignment evaluated only among identifiers genuinely
    represented in all three layers.

    For each such identifier, the three pairwise layer comparisons are scored
    as aligned when the layer-specific copies share at least one community label.
    """
    if not shared_all_three:
        return 0.0

    same_pairs = 0
    total_pairs = 0

    for base in shared_all_three:
        layer_label_sets = []
        for layer in LAYER_NAMES:
            nodes = base_identifier_index[base].get(layer, [])
            layer_label_sets.append({labels[node] for node in nodes})

        for i in range(len(layer_label_sets)):
            for j in range(i + 1, len(layer_label_sets)):
                total_pairs += 1
                if layer_label_sets[i].intersection(layer_label_sets[j]):
                    same_pairs += 1

    return same_pairs / total_pairs if total_pairs else 0.0


def global_objective(
    layer_graphs,
    labels,
    base_identifier_index,
    shared_all_three,
    interlayer_lambda,
):
    """
    J = mean intralayer modularity + lambda * interlayer alignment.
    """
    average_modularity, layer_modularities = modularity_by_layer(
        layer_graphs, labels
    )
    alignment = interlayer_alignment_score(
        labels, base_identifier_index, shared_all_three
    )
    objective = average_modularity + interlayer_lambda * alignment
    return objective, average_modularity, alignment, layer_modularities


def run_mlcla(
    full_graph,
    layer_graphs,
    node_layer,
    node_base,
    base_identifier_index,
    shared_all_three,
    max_iterations=1000,
    patience=40,
    reward_rate=0.25,
    penalty_rate=0.05,
    interlayer_lambda=0.10,
    random_seed=42,
    print_every=25,
):
    """
    Execute MLCLA optimization and retain the best-observed partition.
    """
    rng = np.random.default_rng(random_seed)

    labels = initialize_labels(
        full_graph, node_base, base_identifier_index
    )
    probabilities = initialize_action_probabilities(
        full_graph,
        labels,
        layer_graphs,
        node_layer,
        node_base,
        base_identifier_index,
    )

    best_labels = labels.copy()
    (
        best_objective,
        best_modularity,
        best_alignment,
        best_layer_modularities,
    ) = global_objective(
        layer_graphs,
        labels,
        base_identifier_index,
        shared_all_three,
        interlayer_lambda,
    )
    best_iteration = 0

    history = []
    no_improvement = 0
    nodes = list(full_graph.nodes())

    for iteration in range(1, max_iterations + 1):
        old_labels = labels.copy()

        proposed_labels = {}
        selected_actions = {}
        available_actions = {}

        for node in nodes:
            actions = candidate_actions(
                node,
                labels,
                layer_graphs,
                node_layer,
                node_base,
                base_identifier_index,
            )
            available_actions[node] = actions

            current_probs = dict(probabilities.get(node, {}))
            for action in actions:
                if action not in current_probs:
                    current_probs[action] = 1e-6
            current_probs = normalize_probabilities(
                {action: current_probs[action] for action in actions}
            )

            selected = weighted_choice(rng, current_probs)
            selected_actions[node] = selected
            proposed_labels[node] = selected

        old_objective, _, _, _ = global_objective(
            layer_graphs,
            old_labels,
            base_identifier_index,
            shared_all_three,
            interlayer_lambda,
        )
        proposed_objective, _, _, _ = global_objective(
            layer_graphs,
            proposed_labels,
            base_identifier_index,
            shared_all_three,
            interlayer_lambda,
        )

        accepted_labels = old_labels.copy()

        for node in nodes:
            selected = selected_actions[node]
            actions = available_actions[node]

            old_local = local_score(
                node,
                old_labels[node],
                old_labels,
                layer_graphs,
                node_layer,
                node_base,
                base_identifier_index,
                interlayer_lambda,
            )
            new_local = local_score(
                node,
                selected,
                old_labels,
                layer_graphs,
                node_layer,
                node_base,
                base_identifier_index,
                interlayer_lambda,
            )

            reward = (
                new_local > old_local
                or (
                    proposed_objective >= old_objective
                    and new_local >= old_local
                )
            )

            update_action_probabilities(
                probabilities,
                node,
                selected,
                actions,
                reward,
                reward_rate,
                penalty_rate,
            )

            if reward:
                accepted_labels[node] = selected

        labels = accepted_labels

        (
            current_objective,
            current_modularity,
            current_alignment,
            current_layer_modularities,
        ) = global_objective(
            layer_graphs,
            labels,
            base_identifier_index,
            shared_all_three,
            interlayer_lambda,
        )

        row = {
            "iteration": iteration,
            "objective": current_objective,
            "average_intralayer_modularity": current_modularity,
            "interlayer_alignment": current_alignment,
            "label_changes": sum(
                1 for node in nodes
                if labels[node] != old_labels[node]
            ),
        }
        for layer, q in current_layer_modularities.items():
            row[f"modularity_{layer}"] = q
        history.append(row)

        if current_objective > best_objective:
            best_objective = current_objective
            best_modularity = current_modularity
            best_alignment = current_alignment
            best_layer_modularities = dict(current_layer_modularities)
            best_labels = labels.copy()
            best_iteration = iteration
            no_improvement = 0
        else:
            no_improvement += 1

        if print_every and iteration % print_every == 0:
            LOGGER.info(
                "iteration=%d objective=%.6f avg_modularity=%.6f alignment=%.6f changes=%d",
                iteration,
                current_objective,
                current_modularity,
                current_alignment,
                row["label_changes"],
            )

        if no_improvement >= patience:
            break

    return {
        "best_labels": best_labels,
        "best_iteration": best_iteration,
        "termination_iteration": int(history[-1]["iteration"]) if history else 0,
        "best_objective": best_objective,
        "best_modularity": best_modularity,
        "best_alignment": best_alignment,
        "best_layer_modularities": best_layer_modularities,
        "history": pd.DataFrame(history),
    }


def assignment_table(
    best_labels,
    node_layer,
    node_base,
    shared_all_three,
):
    shared_set = set(shared_all_three)
    rows = []
    for node in sorted(best_labels):
        rows.append({
            "node": node,
            "layer": node_layer[node],
            "base_identifier": node_base[node],
            "community": best_labels[node],
            "genuine_three_layer_shared_gene":
                node_base[node] in shared_set,
        })
    return pd.DataFrame(rows)


def summary_table(
    result,
    full_graph,
    layer_graphs,
    base_identifier_index,
    shared_all_three,
    args,
):
    identifiers_at_least_two = sum(
        1 for layer_map in base_identifier_index.values()
        if len(layer_map) >= 2
    )
    rows = [
        ("total_node_layer_objects", full_graph.number_of_nodes()),
        ("total_supra_network_edges", full_graph.number_of_edges()),
        ("identifiers_represented_in_at_least_two_layers", identifiers_at_least_two),
        ("genuine_three_layer_shared_genes", len(shared_all_three)),
        ("interlayer_lambda", args.lambda_value),
        ("reward_rate", args.reward_rate),
        ("penalty_rate", args.penalty_rate),
        ("max_iterations", args.max_iterations),
        ("patience", args.patience),
        ("random_seed", args.seed),
        ("best_iteration", result["best_iteration"]),
        ("termination_iteration", result["termination_iteration"]),
        ("best_global_objective", result["best_objective"]),
        ("average_intralayer_modularity", result["best_modularity"]),
        ("interlayer_alignment", result["best_alignment"]),
    ]
    for layer in LAYER_NAMES:
        rows.append((
            f"{layer}_nodes",
            layer_graphs[layer].number_of_nodes(),
        ))
        rows.append((
            f"{layer}_intralayer_edges",
            layer_graphs[layer].number_of_edges(),
        ))
        rows.append((
            f"{layer}_modularity",
            result["best_layer_modularities"].get(layer, 0.0),
        ))
    return pd.DataFrame(rows, columns=["metric", "value"])


def close_enough(value, expected, tolerance=5e-5):
    return math.isclose(
        float(value),
        float(expected),
        rel_tol=0.0,
        abs_tol=tolerance,
    )


def validate_primary_run(result, full_graph, shared_all_three):
    """
    Optional manuscript checkpoint validation.
    """
    errors = []

    checks_exact = {
        "total_node_layer_objects": full_graph.number_of_nodes(),
        "total_supra_network_edges": full_graph.number_of_edges(),
        "genuine_three_layer_shared_genes": len(shared_all_three),
        "best_iteration": result["best_iteration"],
        "termination_iteration": result["termination_iteration"],
    }
    for metric, observed in checks_exact.items():
        expected = PRIMARY_EXPECTED[metric]
        if observed != expected:
            errors.append(
                f"{metric}: observed={observed}, expected={expected}"
            )

    checks_float = {
        "best_global_objective": result["best_objective"],
        "average_intralayer_modularity": result["best_modularity"],
        "interlayer_alignment": result["best_alignment"],
        "COPD_gene_coexpression_modularity":
            result["best_layer_modularities"].get("COPD_gene_coexpression"),
        "miRNA_associated_cross_regulatory_modularity":
            result["best_layer_modularities"].get("miRNA_associated_cross_regulatory"),
        "LUAD_gene_coexpression_modularity":
            result["best_layer_modularities"].get("LUAD_gene_coexpression"),
    }
    for metric, observed in checks_float.items():
        expected = PRIMARY_EXPECTED[metric]
        if observed is None or not close_enough(observed, expected):
            errors.append(
                f"{metric}: observed={observed!r}, expected={expected}"
            )

    if errors:
        raise ValueError(
            "Primary-run validation failed:\n  " + "\n  ".join(errors)
        )


def main():
    parser = argparse.ArgumentParser(
        description="Run MLCLA-Net on the harmonized three-layer supra-network."
    )
    parser.add_argument(
        "--supra-edges",
        required=True,
        help="Harmonized executable supra-network edge list.",
    )
    parser.add_argument(
        "--output-dir",
        default="results/selected_mlcla_outputs",
    )
    parser.add_argument(
        "--lambda-value",
        type=float,
        default=0.10,
    )
    parser.add_argument(
        "--reward-rate",
        type=float,
        default=0.25,
    )
    parser.add_argument(
        "--penalty-rate",
        type=float,
        default=0.05,
    )
    parser.add_argument(
        "--max-iterations",
        type=int,
        default=1000,
    )
    parser.add_argument(
        "--patience",
        type=int,
        default=40,
    )
    parser.add_argument(
        "--seed",
        type=int,
        default=42,
    )
    parser.add_argument(
        "--print-every",
        type=int,
        default=25,
    )
    parser.add_argument(
        "--run-label",
        default="primary",
        help="Filename label, e.g. primary, lambda_0.25, lambda_0.50.",
    )
    parser.add_argument(
        "--validate-primary",
        action="store_true",
        help="Require the reported primary-run checkpoints.",
    )
    args = parser.parse_args()

    if not 0.0 <= args.reward_rate <= 1.0:
        raise ValueError("--reward-rate must be between 0 and 1.")
    if not 0.0 <= args.penalty_rate <= 1.0:
        raise ValueError("--penalty-rate must be between 0 and 1.")
    if args.lambda_value < 0:
        raise ValueError("--lambda-value must be non-negative.")
    if args.max_iterations <= 0 or args.patience <= 0:
        raise ValueError("--max-iterations and --patience must be positive.")

    (
        _,
        full_graph,
        layer_graphs,
        node_layer,
        node_base,
    ) = load_supra_network(args.supra_edges)

    base_identifier_index, shared_all_three = build_base_identifier_index(
        node_base, node_layer
    )

    LOGGER.info(
        "Loaded supra-network: nodes=%d edges=%d shared_all_three=%d",
        full_graph.number_of_nodes(),
        full_graph.number_of_edges(),
        len(shared_all_three),
    )
    for layer in LAYER_NAMES:
        LOGGER.info(
            "%s: nodes=%d intralayer_edges=%d",
            layer,
            layer_graphs[layer].number_of_nodes(),
            layer_graphs[layer].number_of_edges(),
        )

    result = run_mlcla(
        full_graph=full_graph,
        layer_graphs=layer_graphs,
        node_layer=node_layer,
        node_base=node_base,
        base_identifier_index=base_identifier_index,
        shared_all_three=shared_all_three,
        max_iterations=args.max_iterations,
        patience=args.patience,
        reward_rate=args.reward_rate,
        penalty_rate=args.penalty_rate,
        interlayer_lambda=args.lambda_value,
        random_seed=args.seed,
        print_every=args.print_every,
    )

    if args.validate_primary:
        validate_primary_run(result, full_graph, shared_all_three)

    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    label = args.run_label.strip().replace(" ", "_")

    assignments = assignment_table(
        result["best_labels"],
        node_layer,
        node_base,
        shared_all_three,
    )
    summary = summary_table(
        result,
        full_graph,
        layer_graphs,
        base_identifier_index,
        shared_all_three,
        args,
    )
    shared = pd.DataFrame({
        "gene": shared_all_three,
        "COPD_gene_layer": "Yes",
        "cross_regulatory_layer": "Yes",
        "LUAD_gene_layer": "Yes",
    })

    assignment_path = output_dir / f"MLCLA_{label}_community_assignments.csv"
    history_path = output_dir / f"MLCLA_{label}_optimization_history.csv"
    summary_path = output_dir / f"MLCLA_{label}_run_summary.csv"
    shared_path = output_dir / "genuine_three_layer_shared_genes_from_input.csv"

    write_table(assignments, assignment_path)
    write_table(result["history"], history_path)
    write_table(summary, summary_path)
    write_table(shared, shared_path)

    LOGGER.info(
        "Best result: iteration=%d termination=%d objective=%.6f "
        "avg_modularity=%.6f alignment=%.6f",
        result["best_iteration"],
        result["termination_iteration"],
        result["best_objective"],
        result["best_modularity"],
        result["best_alignment"],
    )
    LOGGER.info("Saved assignments: %s", assignment_path)
    LOGGER.info("Saved history: %s", history_path)
    LOGGER.info("Saved summary: %s", summary_path)
    LOGGER.info("Saved shared-gene set: %s", shared_path)


if __name__ == "__main__":
    main()
