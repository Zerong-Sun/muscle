"""Record known terminal-processing uncertainty in two published BLI panels."""

import re


HAPTOGLOBIN = "US20260200997A1"
CH1 = "US20250059258A1"
PANELS = {
    HAPTOGLOBIN: (
        range(2, 44),
        "The patent retains encoded initiator methionine in its sequence listing. "
        "Example 1 reports cleavage or mixed preparations without resolving the tested ligand for each sequence ID.",
    ),
    CH1: (
        range(79, 95),
        "Example 1 reports initiator methionine cleavage in many preparations. "
        "The wet terminal state is not specified for individual Table 2 ligands.",
    ),
}


def qualify_affinity(row: dict) -> dict:
    """Keep the observations and full encoded reference chains at their original IDs."""
    source = row["source_id"]
    if source not in PANELS or row["task_id"] != "bli_binding_response":
        return row
    locator = re.fullmatch(r"Example 3, Table 2, SEQ ID NO\. (\d+)", row["source_locator"])
    ids, processing = PANELS[source]
    if locator is None or int(locator[1]) not in ids:
        return row
    if (
        row["evidence_role"] != "direct"
        or row["sequence_status"] != "verified_complete"
        or len(row["chains"]) != 1
        or not row["chains"][0]["sequence"].startswith("M")
        or row.get("duplicate_of")
    ):
        raise ValueError(f"{source}/{row['local_id']}: reviewed BLI row no longer matches its source")

    readout = row["readout"]
    if source == CH1:
        readout = {
            **readout,
            "target_resolution": "exact_analyte_unreported",
            "target_evidence": (
                "Example 3 refers to Example 2, which uses two Fab reagents and an IgG. "
                "Table 2 does not identify which was used for the reported retention."
            ),
            "target_evidence_url": "https://patents.google.com/patent/EP4453014B1/en",
        }
    return {
        **row,
        "sequence_status": "reference_only",
        "construct_metadata": {
            **row["construct_metadata"],
            "sequence_evidence_scope": "full_encoded_chain_with_unresolved_wet_terminal_processing",
            "terminal_processing_evidence": processing,
            "terminal_processing_source": row["source_url"],
            "terminal_processing_locator": "Example 1",
        },
        "readout": readout,
    }
