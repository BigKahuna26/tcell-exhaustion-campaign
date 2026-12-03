#!/usr/bin/env python3
"""Generate the Stage 3 gate fixtures.

Two CLEAN fixtures, both structurally perfect:

    clean_pass/        two candidates survive all five criteria -> the gate must exit 0
    clean_below_bar/   every candidate fails one criterion      -> the gate must exit 1,
                       and the reason must be the advancement count, not a structural error

The clean fixtures are the control the defect fixtures are useless without: a suite of defect
cases alone cannot tell "the gate caught it" from "the gate crashed on import". Defect fixtures
are built by the test suite as one mutation of clean_pass, so each defect test shows that the
gate caught THAT defect.

Numbers here are synthetic and are labelled as such in README.md. No real result is implied.

Usage: python make_fixtures.py [OUTDIR]
"""
import csv
import os
import sys

TUMOURS = ["LUAD", "CRC", "BRCA", "HNSC"]
DONORS = ["D01", "D02", "D03", "D04", "D05", "D06"]
STUDIES = ["STUDY_A", "STUDY_B", "STUDY_C"]


def write(path, header, rows):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(header)
        w.writerows(rows)


def repro_rows(cid, frac_tumour, frac_donor, frac_study):
    """One row per group. A group reproduces when n_called / n_total > 0.5."""
    rows = []
    for gt, groups, frac in (("tumour_type", TUMOURS, frac_tumour),
                             ("donor", DONORS, frac_donor),
                             ("study", STUDIES, frac_study)):
        n_rep = round(frac * len(groups))
        for i, g in enumerate(groups):
            n_total = 10
            n_called = 8 if i < n_rep else 3
            rows.append([cid, gt, g, 400 + 37 * i, n_called, n_total])
    return rows


def build(outdir, below_bar=False):
    cands = [("CAND001", "TOX", "tex_term", 1.42, 0.0001),
             ("CAND002", "BATF", "tpex", 0.98, 0.0007),
             ("CAND003", "ZEB2", "tex_int", 0.81, 0.0031)]
    write(os.path.join(outdir, "regulator_calls.csv"),
          ["candidate_id", "regulator", "subset", "effect_size", "pvalue"],
          [list(c) for c in cands])

    if not below_bar:
        fracs = {"CAND001": (1.0, 0.83, 1.0), "CAND002": (0.75, 0.67, 0.67),
                 "CAND003": (0.75, 0.67, 0.67)}
        dropout = {"CAND001": (1.42, 1.10, 180), "CAND002": (0.98, 0.63, 180),
                   "CAND003": (0.81, 0.22, 180)}            # CAND003 fails J3 only
        stability = {"CAND001": [1, 1, 1], "CAND002": [1, 1, 0], "CAND003": [1, 1, 0]}
        bias = {"CAND001": (1.42, 0.21, 0.55), "CAND002": (0.98, 0.18, 0.44),
                "CAND003": (0.81, 0.17, 0.39)}
    else:
        # Structurally identical, but nothing clears the bar: CAND001 fails cross-study,
        # CAND002 fails the study-bias control, CAND003 fails annotation stability.
        fracs = {"CAND001": (1.0, 0.83, 0.33), "CAND002": (0.75, 0.67, 0.67),
                 "CAND003": (0.75, 0.67, 0.67)}
        dropout = {"CAND001": (1.42, 1.10, 180), "CAND002": (0.98, 0.63, 180),
                   "CAND003": (0.81, 0.58, 180)}
        stability = {"CAND001": [1, 1, 1], "CAND002": [1, 1, 0], "CAND003": [1, 0, 0]}
        bias = {"CAND001": (1.42, 0.21, 0.55), "CAND002": (0.44, 0.18, 0.61),
                "CAND003": (0.81, 0.17, 0.39)}

    rows = []
    for cid, *_ in cands:
        rows += repro_rows(cid, *fracs[cid])
    write(os.path.join(outdir, "reproducibility.csv"),
          ["candidate_id", "group_type", "group", "n_cells", "n_called", "n_total"], rows)

    write(os.path.join(outdir, "defining_gene_dropout.csv"),
          ["candidate_id", "effect_size_full", "effect_size_without_defining_genes",
           "n_defining_genes_removed"],
          [[cid, dropout[cid][0], dropout[cid][1], dropout[cid][2]] for cid, *_ in cands])

    write(os.path.join(outdir, "study_bias_control.csv"),
          ["candidate_id", "effect_size_observed", "null_mean", "null_p95", "n_permutations"],
          [[cid, bias[cid][0], bias[cid][1], bias[cid][2], 200] for cid, *_ in cands])

    variants = ["januszyk_published", "agent_split_v2", "agent_continuum_v1"]
    rows = []
    for cid, *_ in cands:
        for v, called in zip(variants, stability[cid]):
            rows.append([cid, v, called, round(0.9 * (1 + 0.1 * called), 3)])
    write(os.path.join(outdir, "annotation_stability.csv"),
          ["candidate_id", "annotation_variant", "called", "effect_size"], rows)

    hyp = [
        ["CAND001", "TOX", "ENTPD1/CD39 surface programme", "tex_term", "KO",
         "ENTPD1 and HAVCR2 protein fall by flow at day 12",
         "fewer terminally exhausted cells and higher IFNG+TNF double producers",
         "NALM6_repeated_antigen",
         "if TOX KO leaves ENTPD1 unchanged while cytokine production still rises, the effect is "
         "not running through the CD39 programme",
         "high", "moderate"],
        ["CAND002", "BATF", "IL7R / progenitor maintenance", "tpex", "OE",
         "IL7R and TCF7 transcript up at day 8",
         "larger TCF7+ fraction surviving repeated antigen",
         "NALM6_repeated_antigen",
         "if BATF OE expands TCF7+ cells without raising IL7R, the partner assignment is wrong",
         "high", "moderate"],
        ["CAND003", "ZEB2", "CX3CR1 cytotoxic programme", "tex_int", "KO",
         "CX3CR1 and GZMB fall at day 10",
         "reduced killing of BxPC-3 organoids at effector:target 1:1",
         "BxPC3_organoid",
         "if killing is unchanged while CX3CR1 falls, the readout is not downstream of ZEB2 here",
         "high", "moderate"],
    ]
    write(os.path.join(outdir, "hypotheses.csv"),
          ["candidate_id", "regulator", "partner_or_pathway", "subset", "direction",
           "predicted_molecular_readout", "predicted_cell_state_readout", "assay", "falsifier",
           "population_confidence", "mechanism_confidence"], hyp)


def main():
    base = sys.argv[1] if len(sys.argv) > 1 else os.path.dirname(os.path.abspath(__file__))
    build(os.path.join(base, "clean_pass"), below_bar=False)
    build(os.path.join(base, "clean_below_bar"), below_bar=True)
    print("wrote clean_pass/ and clean_below_bar/ under", base)


if __name__ == "__main__":
    main()
