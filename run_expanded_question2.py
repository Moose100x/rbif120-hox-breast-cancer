"""Freeze the Wu HOX screen's eligibility, then test the declared family."""

import argparse
from datetime import datetime, timezone
from hashlib import file_digest, sha256
from importlib.metadata import version
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.stats import false_discovery_control

from analyze_wu_hox_programs import DEFAULT_GENE_SETS, MODULE_LABELS, _read_gene_sets
from hox_detectability import WU_ARCHIVE, _load_wu
from run_hox_family_feasibility import GENES
from run_question2_microenvironment import PATHWAYS, rank_residuals


ROOT = Path(__file__).resolve().parent
OUT = ROOT / "data" / "analysis" / "question2_expanded"
LEGACY = OUT.parent / "question2_microenvironment"
SEED = 20261208
MIN_CELLS = 20
MIN_UMIS = 20_000
MIN_BLOCK = 3
MIN_DONORS = 12
MIN_POS_DONORS = 8
MIN_POS_CELLS = 3
MIN_DISTINCT = 6
MIN_MEMBERS = 20
MIN_FRACTION = .25
TOL = 1e-10


def digest(path):
    with path.open("rb") as handle:
        return file_digest(handle, "sha256").hexdigest()


def inventory(obs):
    records, memberships, seen = [], {}, {}

    def register(level, major, label, positions):
        role = "context" if major in {"Cancer Epithelial", "Normal Epithelial"} else "tme"
        population = f"P{len(records) + 1:03d}"
        status = "observed" if len(positions) else "unavailable"
        key = sha256(positions.tobytes()).hexdigest()
        canonical = seen.get(key, population)
        if status == "observed":
            seen[key] = canonical
            if canonical == population:
                memberships[population] = positions
            else:
                status = "alias"
        donor_count = obs["orig.ident"].iloc[positions].nunique()
        records.append({
            "population_id": population, "canonical_id": canonical, "annotation_level": level,
            "major": major, "population": label, "role": role, "inventory_status": status,
            "raw_cells": len(positions), "raw_donors": donor_count,
        })

    for major, positions in obs.groupby("celltype_major", sort=True).indices.items():
        register("major", major, major, positions)
    blood = obs["celltype_major"].eq("Endothelial") & obs["celltype_minor"].ne("Endothelial Lymphatic LYVE1")
    register("derived", "Endothelial", "Blood vascular endothelium", np.flatnonzero(blood))
    for level in ("celltype_minor", "celltype_subset"):
        for (major, label), positions in obs.groupby(["celltype_major", level], sort=True).indices.items():
            register(level, major, label, positions)
    if not any("adipo" in row["population"].casefold() for row in records):
        register("unavailable", "Adipose-associated", "Adipose-associated cells", np.array([], dtype=int))
    return pd.DataFrame(records), memberships


def make_pseudobulks(obs, positions, totals, mito, hox, signature_counts):
    chosen = obs.iloc[positions]
    ids, inverse = np.unique(chosen["orig.ident"], return_inverse=True)
    aggreg = sparse.csr_matrix((np.ones(len(positions), dtype=np.int64),
                                (inverse, np.arange(len(positions)))), shape=(len(ids), len(positions)))
    panel_counts = aggreg @ hox[positions]
    positive_cells = aggreg @ (hox[positions] > 0).astype(np.int32)
    signature = (aggreg @ signature_counts[positions]).toarray()
    totals_here = totals[positions]
    totals_by_donor = np.asarray(aggreg @ totals_here).ravel()
    subtype_labels = chosen["subtype"].to_numpy()
    state_codes, states = pd.factorize(chosen["celltype_subset"], sort=True)
    state_counts = np.zeros((len(ids), len(states)), dtype=float)
    np.add.at(state_counts, (inverse, state_codes), 1)
    rows = []
    for i, donor in enumerate(ids):
        members = inverse == i
        subtypes = np.unique(subtype_labels[members])
        cells = int(members.sum())
        count = int(totals_by_donor[i])
        reasons = []
        if len(subtypes) != 1 or not subtypes[0]:
            reasons.append("ambiguous_or_missing_subtype")
        if cells < MIN_CELLS:
            reasons.append("too_few_total_cells")
        if count < MIN_UMIS:
            reasons.append("too_few_non_hox_umis")
        rows.append({
            "donor": donor, "subtype": subtypes[0] if len(subtypes) == 1 else "",
            "cells": cells, "non_hox_umis": count, "median_cell_non_hox_umis": float(np.median(totals_here[members])),
            "median_mito_percent": float(np.median(mito[positions[members]])),
            "qc_exclusion": ";".join(reasons),
        })
    donors = pd.DataFrame(rows)
    qc = donors["qc_exclusion"].eq("")
    block_sizes = donors.loc[qc, "subtype"].value_counts()
    donors.loc[qc & donors["subtype"].map(block_sizes).lt(MIN_BLOCK), "qc_exclusion"] = "subtype_block_below_three"
    keep = donors["qc_exclusion"].eq("").to_numpy()
    frame = donors.loc[keep].copy().reset_index(drop=True)
    counts = frame["non_hox_umis"].to_numpy()
    states = state_counts[keep] / frame["cells"].to_numpy()[:, None]
    # The PC sign is arbitrary and has no effect when included as a covariate.
    centered = states - states.mean(axis=0) if len(states) else states
    frame["state_composition_pc1"] = np.nan
    if len(states) > 1 and np.linalg.norm(centered) > TOL:
        u, s, _ = np.linalg.svd(centered, full_matrices=False)
        frame["state_composition_pc1"] = u[:, 0] * s[0]
    hox_expr = np.log2(1 + panel_counts[keep] * 1e6 / counts[:, None])
    program_expr = np.log2(1 + signature[keep] * 1e6 / counts[:, None])
    return donors, frame, hox_expr, positive_cells[keep], signature[keep], program_expr


def population_reason(frame):
    failures = []
    if len(frame) < MIN_DONORS:
        failures.append("fewer_than_12_donors_after_qc")
    if frame["subtype"].nunique() < 2:
        failures.append("fewer_than_two_subtype_blocks")
    return ";".join(failures)


def gene_ledger(population, frame, expression, positive, available):
    restricted = population_reason(frame)
    residuals = rank_residuals(expression, frame["subtype"]) if len(frame) else expression
    rows = []
    for j, gene in enumerate(GENES):
        donors_3 = int((positive[:, j] >= MIN_POS_CELLS).sum())
        distinct = len(np.unique(expression[:, j]))
        failures = [restricted] if restricted else []
        if gene not in available:
            failures.append("hox_feature_unavailable")
        if donors_3 < MIN_POS_DONORS:
            failures.append("fewer_than_eight_donors_with_three_positive_cells")
        if distinct < MIN_DISTINCT:
            failures.append("fewer_than_six_distinct_hox_values")
        if np.linalg.norm(residuals[:, j]) < TOL:
            failures.append("constant_hox_rank_within_subtype")
        rows.append({
            "population_id": population, "hox_gene": gene,
            "donors_with_hox": int((positive[:, j] > 0).sum()), "donors_with_3_positive_cells": donors_3,
            "distinct_hox_values": distinct, "feature_available": gene in available,
            "gene_eligible": not failures, "gene_exclusion": ";".join(failures),
        })
    return rows


def pathway_ledger(population, frame, counts, expression, gmt, signature_index):
    scores, rows = {}, []
    restricted = population_reason(frame)
    for pathway in PATHWAYS:
        source = [gene for gene in gmt[pathway] if gene not in GENES]
        mapped = [gene for gene in source if gene in signature_index]
        ix = [signature_index[gene] for gene in mapped]
        values = expression[:, ix]
        sd = values.std(axis=0, ddof=1) if len(frame) > 1 else np.zeros(len(ix))
        valid = ((counts[:, ix] > 0).sum(axis=0) >= 3) & (sd > 0)
        used = int(valid.sum())
        fraction = used / len(source)
        scores[pathway] = (
            ((values[:, valid] - values[:, valid].mean(axis=0)) / sd[valid]).mean(axis=1)
            if used else np.full(len(frame), np.nan)
        )
        failures = [restricted] if restricted else []
        if used < MIN_MEMBERS:
            failures.append("fewer_than_20_scored_genes")
        if fraction < MIN_FRACTION:
            failures.append("below_25_percent_signature_coverage")
        if not used or np.linalg.norm(rank_residuals(scores[pathway], frame["subtype"])) < TOL:
            failures.append("constant_or_unavailable_pathway_rank_within_subtype")
        rows.append({
            "population_id": population, "gene_set": pathway, "program": MODULE_LABELS[pathway],
            "non_hox_source_genes": len(source), "mapped_genes": len(mapped), "scored_genes": used,
            "scored_fraction": fraction, "pathway_eligible": not failures,
            "pathway_exclusion": ";".join(failures),
        })
    return pd.DataFrame(scores), rows


def make_manifest(populations, genes, pathways):
    keys = populations.merge(pd.DataFrame({"hox_gene": GENES}), how="cross").merge(
        pd.DataFrame({"gene_set": PATHWAYS}), how="cross"
    )
    keys = keys.merge(genes, on=["population_id", "hox_gene"], how="left", validate="many_to_one")
    keys = keys.merge(pathways, on=["population_id", "gene_set"], how="left", validate="many_to_one")
    eligible = keys["gene_eligible"].eq(True) & keys["pathway_eligible"].eq(True)
    feat_missing = keys["feature_available"].eq(False)
    keys["planned_status"] = np.select(
        [keys["inventory_status"].eq("unavailable"), keys["inventory_status"].eq("alias"),
         feat_missing, eligible & keys["role"].eq("context"), eligible],
        ["unavailable", "alias", "unavailable", "eligible_context", "eligible_tme"], default="ineligible",
    )
    keys["exclusion_reason"] = (
        keys["gene_exclusion"].fillna("") + ";" + keys["pathway_exclusion"].fillna("")
    ).str.strip(";")
    keys.loc[keys["inventory_status"].eq("alias"), "exclusion_reason"] = "exact_cell_membership_duplicate"
    keys.loc[keys["inventory_status"].eq("unavailable"), "exclusion_reason"] = "population_annotation_absent"
    keys["program"] = keys["gene_set"].map(MODULE_LABELS)
    return keys


def prepare():
    if (OUT / "frozen_manifest.json").exists():
        raise FileExistsError("A frozen expanded manifest already exists. Preserve it before planning a new run.")
    matrix, symbols, obs = _load_wu()
    if (len(symbols) != len(set(symbols)) or not obs.index.is_unique
            or obs[["orig.ident", "celltype_major", "celltype_minor", "celltype_subset"]].isna().any().any()):
        raise ValueError("Wu count features or cell annotations do not match expected structure.")
    obs["subtype"] = obs["subtype"].fillna("")
    mito = obs["percent.mito"].to_numpy(dtype=float)
    if not np.isfinite(mito).all():
        raise ValueError("Missing per-cell mitochondrial fraction.")
    groups, memberships = inventory(obs)
    index = {gene: i for i, gene in enumerate(symbols)}
    available = [g for g in GENES if g in index]
    hox = np.zeros((len(obs), len(GENES)), dtype=np.int64)
    hox[:, [GENES.index(g) for g in available]] = matrix[[index[g] for g in available], :].T.toarray()
    gmt = _read_gene_sets(DEFAULT_GENE_SETS)
    targets = sorted({g for key in PATHWAYS for g in gmt[key] if g in index and g not in GENES})
    signature_index = {g: i for i, g in enumerate(targets)}
    signature = matrix[[index[g] for g in targets], :].T.tocsr()
    totals = np.asarray(matrix.sum(axis=0)).ravel() - hox.sum(axis=1)
    if (totals < 0).any() or (hox < 0).any():
        raise ValueError("Invalid raw count totals.")
    del matrix
    gene_rows, pathway_rows, qc_rows, prepared_rows, coverage = [], [], [], [], []
    for pop, positions in memberships.items():
        qc, frame, hox_expr, positive, counts, pathway_expr = make_pseudobulks(
            obs, positions, totals, mito, hox, signature
        )
        gene_rows.extend(gene_ledger(pop, frame, hox_expr, positive, available))
        scores, path_rows = pathway_ledger(pop, frame, counts, pathway_expr, gmt, signature_index)
        pathway_rows.extend(path_rows)
        prepared_rows.append(pd.concat([frame, pd.DataFrame(hox_expr, columns=GENES), scores], axis=1)
                             .assign(population_id=pop))
        qc_rows.append(qc.assign(population_id=pop))
        coverage.append({
            "population_id": pop, "retained_donors": len(frame), "retained_cells": int(frame["cells"].sum()),
            "retained_subtypes": frame["subtype"].nunique(), "population_exclusion": population_reason(frame),
        })
    genes = pd.DataFrame(gene_rows)
    pathways = pd.DataFrame(pathway_rows)
    groups = groups.merge(pd.DataFrame(coverage), on="population_id", how="left")
    manifest = make_manifest(groups, genes, pathways)
    files = {
        "population_inventory.csv": groups, "gene_eligibility.csv": genes, "pathway_eligibility.csv": pathways,
        "comparison_manifest.csv": manifest, "donor_qc.csv": pd.concat(qc_rows),
        "prepared_donor_scores.csv": pd.concat(prepared_rows),
    }
    for filename, frame in files.items():
        frame.to_csv(OUT / filename, index=False)
    m = int(manifest["planned_status"].eq("eligible_tme").sum())
    archive = {"file": WU_ARCHIVE.name, "bytes": WU_ARCHIVE.stat().st_size,
               "mtime_ns": WU_ARCHIVE.stat().st_mtime_ns}
    state = {
        "created_utc": datetime.now(timezone.utc).isoformat(), "tme_tests": m,
        "permutations": max(99_999, 40 * m - 1), "seed": SEED, "wu_archive": archive,
        "plan_sha256": digest(OUT / "analysis_plan.md"), "gmt_sha256": digest(DEFAULT_GENE_SETS),
        "prepared_sha256": {name: digest(OUT / name) for name in files},
        "legacy_inputs_sha256": {name: digest(LEGACY / name)
                                  for name in ("analysis_plan.md", "question2_associations.csv", "README.md")},
        "software": {p: version(p) for p in ("numpy", "pandas", "scipy", "anndata")},
    }
    (OUT / "frozen_manifest.json").write_text(json.dumps(state, indent=2) + "\n", encoding="utf-8")
    print(f"Frozen {len(manifest):,} ledger rows and {m:,} TME tests before associations.", flush=True)


def unit_columns(values):
    norms = np.linalg.norm(values, axis=0)
    return np.divide(values, norms, out=np.full_like(values, np.nan), where=norms > TOL)


def rank_units(values, subtype, technical=None):
    return unit_columns(rank_residuals(values, subtype, technical))


def permutation_p(x, y, blocks, observed, n, rng):
    groups = [np.flatnonzero(blocks == block) for block in np.unique(blocks)]
    extreme = np.zeros(observed.shape, dtype=np.int64)
    for start in range(0, n, 1500):
        batch = min(n - start, 1500)
        perm = np.empty((batch, len(blocks)), dtype=np.int64)
        for group in groups:
            perm[:, group] = group[rng.random((batch, len(group))).argsort(axis=1)]
        shuffled = y[perm]
        null = np.einsum("ig,bip->bgp", x, shuffled, optimize=True)
        extreme += (np.abs(null) >= np.abs(observed) - 1e-12).sum(axis=0)
    return (extreme + 1) / (n + 1)


def metrics_for_population(frame, genes, pathways, inferential, n, rng):
    x = frame[genes].to_numpy()
    y = frame[pathways].to_numpy()
    subtype = frame["subtype"].to_numpy()
    x_primary, y_primary = rank_units(x, subtype), rank_units(y, subtype)
    observed = x_primary.T @ y_primary
    if not np.isfinite(observed).all():
        raise ValueError("Frozen eligibility and usable correlations do not agree.")
    unadjusted = np.zeros(len(frame))
    tech = frame[["median_cell_non_hox_umis", "cells", "median_mito_percent"]].to_numpy()
    composition = frame["state_composition_pc1"].to_numpy()
    full_adjusted = np.full(observed.shape, np.nan)
    if np.isfinite(composition).all():
        adjusted_covars = np.column_stack([tech, composition])
        full_adjusted = rank_units(x, subtype, adjusted_covars).T @ rank_units(y, subtype, adjusted_covars)
    leave_out = []
    for i in range(len(frame)):
        keep = np.arange(len(frame)) != i
        leave_out.append(rank_units(x[keep], subtype[keep]).T @ rank_units(y[keep], subtype[keep]))
    loo = np.stack(leave_out)
    min_loo = np.fmin.reduce(loo, axis=0)
    max_loo = np.fmax.reduce(loo, axis=0)
    metrics = {
        "rho_subtype": observed,
        "p_permutation": (permutation_p(x_primary, y_primary, subtype, observed, n, rng)
                          if inferential else np.full(observed.shape, np.nan)),
        "rho_unadjusted": rank_units(x, unadjusted).T @ rank_units(y, unadjusted),
        "rho_subtype_depth_cells_mito": rank_units(x, subtype, tech).T @ rank_units(y, subtype, tech),
        "rho_subtype_technical_state_pc1": full_adjusted,
        "loo_rho_min": min_loo, "loo_rho_max": max_loo,
        "loo_estimable": np.isfinite(loo).sum(axis=0),
        "loo_same_sign": (np.sign(loo) == np.sign(observed)).sum(axis=0),
        "loo_max_abs_delta": np.fmax(abs(min_loo - observed), abs(max_loo - observed)),
    }
    return pd.DataFrame({name: values.ravel() for name, values in metrics.items()},
                        index=pd.MultiIndex.from_product([genes, pathways], names=["hox_gene", "gene_set"]))


def associate():
    state = json.loads((OUT / "frozen_manifest.json").read_text(encoding="utf-8"))
    for name, expected in state["prepared_sha256"].items():
        if digest(OUT / name) != expected:
            raise ValueError(f"The frozen input {name} changed.")
    if digest(OUT / "analysis_plan.md") != state["plan_sha256"]:
        raise ValueError("The frozen analysis plan changed.")
    for name, sha in state["legacy_inputs_sha256"].items():
        if digest(LEGACY / name) != sha:
            raise ValueError(f"The original 18-test analysis file {name} changed.")
    manifest = pd.read_csv(OUT / "comparison_manifest.csv")
    prepared = pd.read_csv(OUT / "prepared_donor_scores.csv")
    eligible = manifest[manifest["planned_status"].isin(["eligible_tme", "eligible_context"])]
    rng = np.random.default_rng(state["seed"])
    rows = []
    for pop, comparisons in eligible.groupby("population_id", sort=True):
        donors = prepared[prepared["population_id"].eq(pop)]
        genes = comparisons["hox_gene"].unique().tolist()
        pathways = comparisons["gene_set"].unique().tolist()
        if len(comparisons) != len(genes) * len(pathways):
            raise ValueError("Expected a rectangular prespecified comparison grid per population.")
        inferential = comparisons["planned_status"].eq("eligible_tme").all()
        metrics = metrics_for_population(donors, genes, pathways, inferential, state["permutations"], rng)
        rows.append(metrics.reset_index().assign(population_id=pop))
        print(f"{pop}: {len(comparisons)} {'tests' if inferential else 'contextual estimates'}", flush=True)
    result = manifest.merge(pd.concat(rows), on=["population_id", "hox_gene", "gene_set"],
                            how="left", validate="one_to_one")
    tested = result["planned_status"].eq("eligible_tme")
    if tested.sum() != state["tme_tests"] or not np.array_equal(tested, result["p_permutation"].notna()):
        raise ValueError("Result p-values do not match the declared testing family.")
    result["bh_q_expanded"] = np.nan
    result["by_q_expanded"] = np.nan
    for method in ("bh", "by"):
        result.loc[tested, f"{method}_q_expanded"] = false_discovery_control(
            result.loc[tested, "p_permutation"].to_numpy(), method=method
        )
    result["result_status"] = result["planned_status"].replace({"eligible_context": "context_only"})
    result.loc[tested, "result_status"] = np.where(
        result.loc[tested, "bh_q_expanded"].lt(.05), "tested_bh_lt_0_05", "tested_nonsignificant"
    )
    result.to_csv(OUT / "all_comparisons.csv", index=False)
    result.loc[tested].to_csv(OUT / "tested_associations.csv", index=False)
    result.loc[~tested].to_csv(OUT / "untested_comparisons.csv", index=False)
    print(f"Completed {tested.sum():,} tests and global BH/BY adjustments.", flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("stage", choices=("prepare", "associate"))
    stage = cli.parse_args().stage
    {"prepare": prepare, "associate": associate}[stage]()
