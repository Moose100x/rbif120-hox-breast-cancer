"""Test prespecified HOX–program associations in Wu tumor microenvironment lineages."""

from hashlib import file_digest
from importlib.metadata import version
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import rankdata

from analyze_wu_hox_programs import (
    DEFAULT_GENE_SETS, MODULE_LABELS, _benjamini_hochberg, _read_gene_sets,
)
from hox_detectability import WU_ARCHIVE, _load_wu


ROOT = Path(__file__).resolve().parent
OUTPUT = ROOT / "data" / "analysis" / "question2_microenvironment"
FAMILY_SCREEN = OUTPUT.parent / "hox_family_feasibility" / "population_metrics.csv"
PAIRS = (
    ("cancer_associated_fibroblast", "CAFs", "CAFs", "HOXC9"),
    ("vascular_endothelial", "Blood vascular endothelium", "Endothelial", "HOXB7"),
    ("perivascular_like", "Perivascular-like", "PVL", "HOXC9"),
)
PATHWAYS = (
    "HALLMARK_FATTY_ACID_METABOLISM", "HALLMARK_CHOLESTEROL_HOMEOSTASIS",
    "REACTOME_PHOSPHOLIPID_METABOLISM", "REACTOME_MEMBRANE_TRAFFICKING",
    "REACTOME_EXTRACELLULAR_MATRIX_ORGANIZATION", "HALLMARK_ANGIOGENESIS",
)
PREDICTORS = {gene for _, _, _, gene in PAIRS}
N_PERMUTATIONS = 99_999
SEED = 20261208


def pseudobulk(matrix, obs, selected, gene_index):
    columns = np.flatnonzero(selected)
    cell_depth = np.asarray(matrix[:, columns].sum(axis=0)).ravel()
    predictor = matrix[gene_index, columns].toarray().ravel()
    metadata = obs.iloc[columns][["orig.ident", "subtype"]]
    if metadata.isna().any().any():
        raise ValueError("Missing donor identity or clinical subtype.")
    counts, donors = [], []
    for donor, group in metadata.groupby("orig.ident", sort=True).indices.items():
        labels = metadata["subtype"].iloc[group].unique()
        if len(labels) != 1:
            raise ValueError(f"Multiple clinical subtype labels for {donor}.")
        counts.append(np.asarray(matrix[:, columns[group]].sum(axis=1)).ravel())
        donors.append({
            "donor": donor,
            "subtype": labels[0],
            "cells": len(group),
            "positive_cells": int((predictor[group] > 0).sum()),
            "median_non_predictor_umis": float(np.median(cell_depth[group] - predictor[group])),
        })
    frame = pd.DataFrame(donors)
    counts = np.vstack(counts)
    frame["total_umis"] = counts.sum(axis=1)
    frame["hox_umis"] = counts[:, gene_index]
    if (frame["total_umis"] <= 0).any():
        raise ValueError("Empty pseudobulk.")
    transformed = np.log2(1 + 1e6 * counts / frame["total_umis"].to_numpy()[:, None])
    frame["hox_log2_cpm_plus_1"] = transformed[:, gene_index]
    return frame, transformed


def rank_residuals(values, blocks, covariates=None):
    ranked = rankdata(values, axis=0)
    design = pd.get_dummies(blocks, dtype=float).to_numpy()
    if covariates is not None:
        design = np.column_stack((design, rankdata(covariates, axis=0)))
    return ranked - design @ np.linalg.lstsq(design, ranked, rcond=None)[0]


def correlations(x, y):
    scale = np.linalg.norm(x, axis=-1)[..., None] * np.linalg.norm(y, axis=0)
    if np.any(scale < 1e-10):
        raise ValueError("Constant predictor or pathway after adjustment.")
    return (x @ y) / scale


def associate(donors, scores, rng):
    x = donors["hox_log2_cpm_plus_1"].to_numpy()
    y = scores.to_numpy()
    subtype = donors["subtype"].to_numpy()
    x_res, y_res = rank_residuals(x, subtype), rank_residuals(y, subtype)
    observed = correlations(x_res, y_res)
    unadjusted = correlations(rank_residuals(x, np.zeros(len(x))),
                              rank_residuals(y, np.zeros(len(x))))
    counts = np.zeros(len(observed), dtype=np.int64)
    groups = [np.flatnonzero(subtype == label) for label in np.unique(subtype)]
    for start in range(0, N_PERMUTATIONS, 5000):
        n = min(5000, N_PERMUTATIONS - start)
        permuted = np.empty((n, len(x)), dtype=float)
        for indexes in groups:
            order = rng.random((n, len(indexes))).argsort(axis=1)
            permuted[:, indexes] = x_res[indexes][order]
        null = correlations(permuted, y_res)
        counts += (np.abs(null) >= np.abs(observed) - 1e-12).sum(axis=0)
    technical = donors[["median_non_predictor_umis", "cells"]].to_numpy()
    adjusted = correlations(rank_residuals(x, subtype, technical),
                            rank_residuals(y, subtype, technical))
    omitted = []
    for i, donor in enumerate(donors["donor"]):
        keep = np.arange(len(x)) != i
        omitted.append(correlations(rank_residuals(x[keep], subtype[keep]),
                                    rank_residuals(y[keep], subtype[keep])))
    loo = pd.DataFrame(omitted, columns=scores.columns, index=donors["donor"])
    return pd.DataFrame({
        "gene_set": scores.columns, "rho_subtype_adjusted": observed,
        "p_permutation_two_sided": (counts + 1) / (N_PERMUTATIONS + 1),
        "rho_unadjusted": unadjusted, "rho_subtype_depth_cells_adjusted": adjusted,
        "loo_rho_min": loo.min().to_numpy(), "loo_rho_max": loo.max().to_numpy(),
        "loo_same_sign": (np.sign(loo.to_numpy()) == np.sign(observed)).sum(axis=0),
    }), loo


def plot_results(results, output):
    programs = [MODULE_LABELS[g] for g in PATHWAYS]
    lineages = [f"{label} · {gene}" for _, label, _, gene in PAIRS]
    rho = results["rho_subtype_adjusted"].to_numpy().reshape(len(PAIRS), len(PATHWAYS))
    q = results["bh_q_18_tests"].to_numpy().reshape(rho.shape)
    fig, ax = plt.subplots(figsize=(12.5, 4.5), layout="constrained")
    image = ax.imshow(rho, vmin=-1, vmax=1, cmap="RdBu_r", aspect="auto")
    ax.set_xticks(range(len(PATHWAYS)), [
        p.replace(" metabolism", "\nmetabolism").replace(" homeostasis", "\nhomeostasis")
         .replace(" trafficking", "\ntrafficking").replace(" organization", "\norganization")
        for p in programs
    ])
    ax.set_yticks(range(len(PAIRS)), lineages)
    ax.tick_params(length=0, pad=8)
    for i, row in enumerate(rho):
        for j, coef in enumerate(row):
            ax.text(j, i, f"ρ {coef:+.2f}\nq {q[i, j]:.3f}", ha="center", va="center",
                    color="white" if abs(coef) > .65 else "#132D42", fontsize=11)
    fig.colorbar(image, ax=ax, shrink=.76, label="Subtype-adjusted rank correlation")
    ax.set_title("HOX expression and pathway scores in the Wu tumor microenvironment",
                 loc="left", fontsize=16, weight="bold", pad=15)
    fig.supxlabel("Donor pseudobulks • two-sided within-subtype permutations • BH across all 18 tests",
                 fontsize=10, color="#405A6B")
    fig.savefig(output, dpi=210, facecolor="white")
    plt.close(fig)


def main():
    """Read the existing Wu archive and write outputs in the secondary-question folder."""
    matrix, genes, obs = _load_wu()
    if len(genes) != len(set(genes)) or not obs.index.is_unique:
        raise ValueError("Expected unique Wu feature and cell IDs.")
    indexes = {gene: i for i, gene in enumerate(genes)}
    gmt = _read_gene_sets(DEFAULT_GENE_SETS)
    rng = np.random.default_rng(SEED)
    family = pd.read_csv(FAMILY_SCREEN)
    results, all_donors, all_omissions, coverage = [], [], [], []
    for population, label, annotation, gene in PAIRS:
        mask = obs["celltype_major"].eq(annotation)
        if annotation == "Endothelial":
            mask &= obs["celltype_minor"].ne("Endothelial Lymphatic LYVE1")
        donors, expression = pseudobulk(matrix, obs, mask.to_numpy(), indexes[gene])
        prior = family.loc[
            family["study"].eq("Wu") & family["population"].eq(population) & family["gene"].eq(gene)
        ].iloc[0]
        detected = int(donors["positive_cells"].gt(0).sum())
        detected_10 = int(donors["positive_cells"].ge(10).sum())
        if (
            donors["cells"].sum() != prior["population_cells"]
            or len(donors) != prior["population_donors"]
            or detected != prior["donors_detected_ge_1_cell"]
            or detected_10 != prior["donors_detected_ge_10_cells"]
            or detected_10 < 10
        ):
            raise ValueError(f"Unexpected cohort or inadequate HOX coverage for {population}.")
        scores = {}
        for gene_set in PATHWAYS:
            genes_in_set = gmt[gene_set]
            mapped = [g for g in genes_in_set if g in indexes and g not in PREDICTORS]
            data = expression[:, [indexes[g] for g in mapped]]
            sd = data.std(axis=0, ddof=1)
            variable = sd > 0
            if variable.sum() < 10:
                raise ValueError(f"Insufficient variable genes for {population}, {gene_set}.")
            scores[gene_set] = ((data[:, variable] - data[:, variable].mean(axis=0))
                                / sd[variable]).mean(axis=1)
            coverage.append({
                "population": population, "gene_set": gene_set, "source_members": len(genes_in_set),
                "hoX_predictors_removed": ";".join(sorted(PREDICTORS.intersection(genes_in_set))),
                "mapped_members": len(mapped), "variable_mapped_members": int(variable.sum()),
            })
        score_df = pd.DataFrame(scores)
        association, loo = associate(donors, score_df, rng)
        results.append(association.assign(
            population=population, population_label=label, hox_gene=gene,
            population_cells=int(donors["cells"].sum()), donors=len(donors),
            donors_detected=detected, donors_with_10_positive_cells=detected_10,
        ))
        all_donors.append(pd.concat([donors, score_df], axis=1).assign(population=population, hox_gene=gene))
        all_omissions.append(loo.reset_index().melt(id_vars="donor", var_name="gene_set", value_name="rho")
                             .rename(columns={"donor": "omitted_donor"}).assign(population=population))
        print(f"{label}: {len(donors)} donors, {detected_10} with at least ten positive cells", flush=True)

    full = pd.concat(results, ignore_index=True)
    if len(full) != 18 or full["p_permutation_two_sided"].isna().any():
        raise ValueError("Expected complete results for all 18 tests.")
    full["program"] = full["gene_set"].map(MODULE_LABELS)
    full["bh_q_18_tests"] = _benjamini_hochberg(full["p_permutation_two_sided"])
    full.to_csv(OUTPUT / "question2_associations.csv", index=False)
    pd.concat(all_donors).to_csv(OUTPUT / "question2_donor_pseudobulks_and_scores.csv", index=False)
    pd.concat(all_omissions).to_csv(OUTPUT / "question2_leave_one_donor_out.csv", index=False)
    pd.DataFrame(coverage).to_csv(OUTPUT / "question2_module_coverage.csv", index=False)
    annotation = obs.groupby(["celltype_major", "celltype_minor"], observed=True).size()
    annotation.rename("cells").to_csv(OUTPUT / "wu_annotation_inventory.csv")
    plot_results(full, OUTPUT / "question2_association_heatmap.png")
    hashes = {}
    for source in (DEFAULT_GENE_SETS, FAMILY_SCREEN, OUTPUT / "analysis_plan.md"):
        with source.open("rb") as handle:
            hashes[source.name] = file_digest(handle, "sha256").hexdigest()
    provenance = {
        "wu_archive": WU_ARCHIVE.name, "wu_archive_bytes": WU_ARCHIVE.stat().st_size,
        "wu_archive_mtime_ns": WU_ARCHIVE.stat().st_mtime_ns,
        "sha256": hashes, "seed": SEED, "permutations": N_PERMUTATIONS,
        "software": {p: version(p) for p in ("numpy", "pandas", "scipy", "matplotlib")},
    }
    (OUTPUT / "provenance.json").write_text(json.dumps(provenance, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
