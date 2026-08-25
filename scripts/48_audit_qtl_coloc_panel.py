#!/usr/bin/env python3
import csv
import sys
from collections import Counter
from pathlib import Path
from urllib.parse import urlparse


REQUIRED_COLUMNS = {
    "panel_id",
    "role",
    "study_id",
    "dataset_id",
    "catalog_release",
    "study_label",
    "tissue_or_cell",
    "condition",
    "sample_size",
    "quant_method",
    "study_type",
    "pmid",
    "genome_build",
    "primary_data_url",
    "index_or_access",
    "credible_set_url",
    "execution_rule",
    "verification_status",
}
ALLOWED_ROLES = {"primary", "replication", "cell_specificity", "sensitivity"}
ALLOWED_RELEASES = {"r7", "r8_beta"}
PRIMARY_CELL_CLASSES = {"skin", "monocyte", "CD4", "CD8"}


def fail(message):
    print(f"FAIL\t{message}")
    return 1


def main():
    root = Path(__file__).resolve().parents[1]
    panel_path = root / "config" / "vitiligo_qtl_coloc_panel.tsv"
    errors = 0

    with panel_path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        missing = REQUIRED_COLUMNS - set(reader.fieldnames or [])
        if missing:
            return fail(f"missing_columns={','.join(sorted(missing))}")
        rows = list(reader)

    if not rows:
        return fail("panel_is_empty")

    panel_ids = [row["panel_id"] for row in rows]
    dataset_ids = [row["dataset_id"] for row in rows]
    for label, values in (("panel_id", panel_ids), ("dataset_id", dataset_ids)):
        duplicates = sorted(value for value, count in Counter(values).items() if count > 1)
        if duplicates:
            errors += fail(f"duplicate_{label}={','.join(duplicates)}")

    for row in rows:
        prefix = row["panel_id"] or "unknown"
        if row["role"] not in ALLOWED_ROLES:
            errors += fail(f"{prefix}:invalid_role={row['role']}")
        if row["catalog_release"] not in ALLOWED_RELEASES:
            errors += fail(f"{prefix}:invalid_release={row['catalog_release']}")
        if not row["sample_size"].isdigit() or int(row["sample_size"]) <= 0:
            errors += fail(f"{prefix}:invalid_sample_size={row['sample_size']}")
        if row["genome_build"] != "GRCh38":
            errors += fail(f"{prefix}:unexpected_qtl_build={row['genome_build']}")
        for column in ("primary_data_url", "credible_set_url"):
            parsed = urlparse(row[column])
            if parsed.scheme != "https" or parsed.netloc != "ftp.ebi.ac.uk":
                errors += fail(f"{prefix}:invalid_{column}")
        if row["catalog_release"] == "r7" and row["role"] in {"primary", "replication"}:
            if not row["index_or_access"].endswith(".tbi"):
                errors += fail(f"{prefix}:r7_region_access_requires_tbi")
        if row["catalog_release"] == "r8_beta" and "no_tabix" not in row["index_or_access"]:
            errors += fail(f"{prefix}:r8_access_mode_not_explicit")

    primary_rows = [row for row in rows if row["role"] == "primary"]
    observed = set()
    for row in primary_rows:
        label = row["tissue_or_cell"]
        if label.startswith("skin"):
            observed.add("skin")
        for cell_class in ("monocyte", "CD4", "CD8"):
            if cell_class in label:
                observed.add(cell_class)
    missing_primary = PRIMARY_CELL_CLASSES - observed
    if missing_primary:
        errors += fail(f"missing_primary_classes={','.join(sorted(missing_primary))}")
    if len(primary_rows) != 5:
        errors += fail(f"expected_5_primary_rows_observed_{len(primary_rows)}")

    if errors:
        print(f"SUMMARY\tFAIL\trows={len(rows)}\terrors={errors}")
        return 1
    role_counts = Counter(row["role"] for row in rows)
    counts = ",".join(f"{role}={role_counts[role]}" for role in sorted(role_counts))
    print(f"SUMMARY\tPASS\trows={len(rows)}\t{counts}")
    print("GATE\tQTL_PANEL_LOCKED\tlarge_downloads_not_authorized")
    return 0


if __name__ == "__main__":
    sys.exit(main())

