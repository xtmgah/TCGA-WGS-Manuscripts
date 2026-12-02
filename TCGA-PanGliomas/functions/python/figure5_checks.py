"""Recompute displayed gain timing comparisons and primary ecDNA summaries."""

import hashlib
import numpy as np


def gain_tests(data):
    groups = ["GBM-1", "GBM-2", "GBM-3"]
    table = data["gain_time"]
    samples = {g: table.loc[table.Group == g, "Mean_time"].to_numpy() for g in groups}
    seed = 2026111901 + int(hashlib.sha256(b"all_chromosomes").hexdigest()[:8], 16)
    rng = np.random.default_rng(seed)
    boot = {
        g: rng.choice(v, size=(10000, len(v)), replace=True).mean(axis=1)
        for g, v in samples.items()
    }
    reference = data["gain_q"].copy()
    values = []
    for row in reference.itertuples():
        x, y = samples[row.A], samples[row.B]
        effect = x.mean() - y.mean()
        ci = np.quantile(boot[row.A] - boot[row.B], [0.025, 0.975])
        np.testing.assert_allclose(
            [len(x), len(y), effect, *ci],
            [row.N_A, row.N_B, row.Difference, row.CI_low, row.CI_high],
            atol=1e-12,
        )
        combined = np.r_[x, y]
        exceed = 0
        for start in range(0, 19999, 500):
            order = np.argsort(
                rng.random((min(500, 19999 - start), len(combined))), axis=1
            )
            total = combined[order[:, : len(x)]].sum(axis=1)
            perm = total / len(x) - (combined.sum() - total) / len(y)
            exceed += np.count_nonzero(abs(perm) >= abs(effect) - 1e-14)
        values.append((1 + exceed) / 20000)
    values = np.array(values)
    idx = np.argsort(values)
    q = np.empty(3)
    q[idx] = np.minimum.accumulate((3 * values[idx] / np.arange(1, 4))[::-1])[::-1]
    np.testing.assert_allclose(values, reference.P_permutation, rtol=0, atol=1e-14)
    np.testing.assert_allclose(q, reference.BH_q_main_family, rtol=0, atol=1e-14)
    reference["q"] = q
    return reference


def check_ecdna(data):
    roster = data["oncogene_count"].reset_index(names="tumor")
    calls = data["ecdna_calls"].drop_duplicates()
    counts = calls.groupby("tumor").gene.nunique().reindex(roster.tumor, fill_value=0)
    np.testing.assert_array_equal(counts, roster.n_distinct_oncogenes)
    # This comparison also checks the zero-oncogene tumors in the denominator.
    den = roster.groupby("DN_Group").size()
    np.testing.assert_array_equal(den, [97, 85, 44])
    for row in data["genes"].itertuples():
        tumors = calls.loc[
            (calls.DN_Group == row.DN_Group) & (calls.gene == row.gene), "tumor"
        ]
        assert tumors.nunique() == row.positive and den[row.DN_Group] == row.denominator
        np.testing.assert_allclose(100 * tumors.nunique() / den[row.DN_Group], row.pct)
    for row in data["pairs"].itertuples():
        group = calls.loc[calls.DN_Group == row.DN_Group]
        both = set(group.loc[group.gene == row.gene_1, "tumor"]) & set(
            group.loc[group.gene == row.gene_2, "tumor"]
        )
        assert len(both) == row.positive and row.denominator == den[row.DN_Group]
        np.testing.assert_allclose(100 * len(both) / row.denominator, row.pct)
    for row in data["amplicon_rates"].itertuples():
        counts = (
            data["amplicons"]
            .query("DN_Group==@row.DN_Group and amplicon_class==@row.amplicon_class")
            .n_amplicons
        )
        np.testing.assert_array_equal(
            [len(counts), sum(counts > 0), sum(counts)],
            [row.total, row.positive, row.n_features],
        )
    np.testing.assert_array_equal(
        data["egfr_rna"].groupby("DN_Group").size(), [85, 67, 59]
    )
    np.testing.assert_array_equal(
        data["rna_state"].groupby("DN_Group").size(), [85, 67, 59]
    )
    return {
        "primary_ecDNA_tumors": int(den.sum()),
        "oncogene_prevalences": len(data["genes"]),
        "pair_prevalences": len(data["pairs"]),
        "architecture_group_class_counts": len(data["amplicon_rates"]),
    }
